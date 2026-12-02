#!/usr/bin/env python3
"""
Monthly (and annual) ERA5 statistics from the daily archive built by era5_gee_daily.py
(local, no Earth Engine).

    python era5_monthly.py                       # settings from era5_monthly.local.json
    python era5_monthly.py --config other.json   # another settings file
    python era5_monthly.py --only TAS            # some products only
    python era5_monthly.py --dry-run             # plan only

Each monthly statistic is a statistic over the days of a calendar month of one daily
statistic, named MONTHLY-<monthly statistic>-D<daily statistic>:

    TAS MONTHLY-MEAN-DMAX = monthly mean of the daily maximum 2 m temperature

One file per product-statistic-year, next to the daily files, 12 time steps:

    <archive_root>/{VAR}/MONTHLY/COPERNICUS_ERA5_{VAR}_MONTHLY-{M}-D{D}_{EXTENT}_{YEAR}.nc

With "frequencies": ["MONTHLY", "ANNUAL"] the same statistics are also computed over the
days of each calendar year (from the daily values, so annual maxima and the circular mean
of directions are exact), one file per year with one time step:

    <archive_root>/{VAR}/ANNUAL/COPERNICUS_ERA5_{VAR}_ANNUAL-{M}-D{D}_{EXTENT}_{YEAR}.nc

Time convention (forward, as the daily files): time = month start (00:00 UTC) and the
value covers [month start, next month start); a CF ``time_bnds`` variable states it.
Months are made of UTC days. A month is written only when the daily file holds all of
its days (daily files are kept only for complete years, so this is a safeguard), and any
missing daily value makes the monthly value missing (no partial months).

Settings live in a sidecar JSON next to this script (era5_monthly.local.json, not
tracked by git; template: era5_monthly.example.json):

    archive_root : folder holding {VAR}/DAILY/ of one extent (required)
    extent_alias : extent name in the file names, e.g. "SA" (required)
    years        : explicit list of years, or omitted = every year with daily files
    overwrite    : true = rebuild files that exist (default false: a file is rebuilt
                   only when its daily source is newer)
    compression  : "int16" (default) | "rounded" | "none" (as era5_gee_daily.py)
    decimals     : decimals kept per product, merged over the defaults below
    frequencies  : ["MONTHLY"] (default) and/or "ANNUAL"
    products     : {"TAS": ["MEAN-DMEAN", "MEAN-DMAX"], ...} (required), see MONTHLY_STATS

Exit codes: 0 ok, 1 some files failed, 2 settings error, 130 interrupted.
"""

from __future__ import annotations

import argparse
import calendar
import datetime as dt
import json
import logging
import re
import sys
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

DEFAULT_CONFIG = Path(__file__).resolve().with_name(Path(__file__).stem + ".local.json")
EPOCH = "1950-01-01"
COMPRESSION_MODES = ("int16", "rounded", "none")
KNOWN_KEYS = {"archive_root", "extent_alias", "years", "overwrite", "compression", "frequencies",
              "decimals", "products"}
# decimals kept (precision 10**-decimals), as era5_gee_daily.py; monthly totals that do
# not fit int16 at this precision get coarser steps automatically (logged)
DEFAULT_DECIMALS = {"PPT": 2, "AET": 2, "PET": 2, "Q": 2, "WDS": 2, "WDA": 2, "SWVL": 4, "TAS": 2}

# daily statistic code (file name) -> word used in texts and the CF method
DAILY_WORDS = {"MEAN": ("mean", "mean"), "MAX": ("maximum", "maximum"),
               "MIN": ("minimum", "minimum"), "SUM": ("total", "sum"),
               "T": ("duration", "sum")}
# monthly statistic -> (word in texts, CF method, reducer)
MONTHLY_WORDS = {"MEAN": ("mean", "mean"), "MAX": ("maximum", "maximum"),
                 "MIN": ("minimum", "minimum"), "SUM": ("sum", "sum")}

# allowed monthly statistics per product (monthly-daily); WDA MEAN-DMEAN is circular
MONTHLY_STATS = {
    "PPT": {"SUM-DSUM", "MAX-DMAX", "SUM-DT"},
    "TAS": {"MEAN-DMEAN", "MEAN-DMAX", "MAX-DMAX", "MEAN-DMIN", "MIN-DMIN"},
    "Q": {"SUM-DSUM", "MAX-DMAX"},
    "AET": {"SUM-DSUM"},
    "PET": {"SUM-DSUM"},
    "WDS": {"MEAN-DMEAN", "MAX-DMAX"},
    "WDA": {"MEAN-DMEAN"},
    "SWVL1": {"MEAN-DMEAN"}, "SWVL2": {"MEAN-DMEAN"}, "SWVL3": {"MEAN-DMEAN"},
    "SWVL4": {"MEAN-DMEAN"},
}

# caveats carried into the description of the monthly files
CAVEATS = {
    ("TAS", "MAX"): "Daily maxima are the largest of the 24 hourly samples, so they slightly "
                    "underestimate the true daily maximum.",
    ("TAS", "MIN"): "Daily minima are the smallest of the 24 hourly samples, so they slightly "
                    "overestimate the true daily minimum.",
    ("PET", "SUM"): "ERA5 changed the definition of potential evaporation in November 2021; "
                    "long series may show a break there.",
    ("WDA", "MEAN"): "Circular (unit-vector) mean of the daily directions: every day counts the "
                     "same whatever its wind speed (the daily values are themselves unit-vector "
                     "means of the hourly directions, all hours weighted equally).",
    ("PPT", "T"): "Daily duration = hours of the UTC day with at least 1 mm of precipitation; "
                  "the monthly or annual value is their sum (hours in the period).",
}

# aggregation period: resample rule, next-period offset, words for texts
FREQS = {
    "MONTHLY": {"rule": "MS", "offset": pd.offsets.MonthBegin(1), "adj": "monthly",
                "period": "calendar month", "start": "month start", "unit": "month"},
    "ANNUAL": {"rule": "YS", "offset": pd.offsets.YearBegin(1), "adj": "annual",
               "period": "calendar year", "start": "year start", "unit": "year"},
}

log = logging.getLogger("era5_monthly")


# --------------------------------------------------------------------------- #
# Settings
# --------------------------------------------------------------------------- #
@dataclass
class Config:
    path: Path
    archive_root: Path
    extent_alias: str
    years: list | None
    overwrite: bool
    compression: str
    decimals: dict
    products: dict
    frequencies: list


def load_config(path: Path) -> Config:
    if not path.exists():
        raise ValueError(f"settings file not found: {path}\n"
                         "Copy era5_monthly.example.json to era5_monthly.local.json and fill it in.")
    with open(path, "r", encoding="utf-8") as f:
        raw = json.load(f)
    missing = [k for k in ("archive_root", "extent_alias", "products") if k not in raw]
    if missing:
        raise ValueError(f"{path.name}: missing key(s) {missing}")
    ignored = set(raw) - KNOWN_KEYS
    if ignored:
        log.warning("settings keys ignored: %s", ", ".join(sorted(ignored)))
    years = raw.get("years")
    if years is not None and not (isinstance(years, list) and years
                                  and all(isinstance(y, int) for y in years)):
        raise ValueError("'years' must be an explicit list of integers, or be omitted (all years)")
    compression = raw.get("compression", "int16")
    if compression not in COMPRESSION_MODES:
        raise ValueError(f"'compression' must be one of {COMPRESSION_MODES}")
    products = {str(k).upper(): [str(s).upper() for s in v] for k, v in raw["products"].items()}
    for p, stats in products.items():
        if p not in MONTHLY_STATS:
            raise ValueError(f"unknown product {p}; known: {sorted(MONTHLY_STATS)}")
        bad = [s for s in stats if s not in MONTHLY_STATS[p]]
        if bad:
            raise ValueError(f"{p}: unknown monthly statistic(s) {bad}; allowed: "
                             f"{sorted(MONTHLY_STATS[p])}")
    freqs = [str(f).upper() for f in raw.get("frequencies", ["MONTHLY"])]
    bad = [f for f in freqs if f not in FREQS]
    if bad or not freqs:
        raise ValueError(f"'frequencies' must be a list of {sorted(FREQS)}")
    return Config(path=path, archive_root=Path(raw["archive_root"]), frequencies=freqs,
                  extent_alias=str(raw["extent_alias"]).upper(),
                  years=sorted(set(years)) if years else None,
                  overwrite=bool(raw.get("overwrite", False)), compression=compression,
                  decimals={**DEFAULT_DECIMALS, **raw.get("decimals", {})}, products=products)


def setup_logging(log_dir: Path) -> Path:
    root = logging.getLogger()
    root.setLevel(logging.DEBUG)
    fmt = logging.Formatter("%(asctime)s %(levelname)-7s %(message)s", "%H:%M:%S")
    console = logging.StreamHandler()
    console.setLevel(logging.INFO)
    console.setFormatter(fmt)
    root.addHandler(console)
    log_dir.mkdir(parents=True, exist_ok=True)
    stamp = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%d-%H%M%SZ")
    path = log_dir / f"era5_monthly_{stamp}.log"
    fh = logging.FileHandler(path, encoding="utf-8")
    fh.setLevel(logging.DEBUG)
    fh.setFormatter(fmt)
    root.addHandler(fh)
    return path


# --------------------------------------------------------------------------- #
# Names and texts
# --------------------------------------------------------------------------- #
def split_stat(stat: str) -> tuple[str, str]:
    """'MEAN-DMAX' -> ('MEAN', 'MAX')."""
    m, d = stat.split("-D", 1)
    return m, d


def daily_path(cfg: Config, product: str, dstat: str, year: int) -> Path:
    return (cfg.archive_root / product / "DAILY"
            / f"COPERNICUS_ERA5_{product}_DAILY-{dstat}_{cfg.extent_alias}_{year}.nc")


def monthly_path(cfg: Config, product: str, stat: str, year: int, freq: str = "MONTHLY") -> Path:
    return (cfg.archive_root / product / freq
            / f"COPERNICUS_ERA5_{product}_{freq}-{stat}_{cfg.extent_alias}_{year}.nc")


def texts(product: str, mstat: str, dstat: str, daily_long: str, daily_cell: str,
          freq: str = "MONTHLY"):
    """(long_name, cell_methods, description) of a monthly or annual statistic."""
    F = FREQS[freq]
    mword, mcf = MONTHLY_WORDS[mstat]
    dword, dcf = DAILY_WORDS[dstat]
    circular = product == "WDA"
    if circular:
        mword = "circular mean"
    long_name = f"{F['adj']} {mword} of the {daily_long}"
    # CF 1.8 sect. 7.4: statistic within days, then over the days of the month
    cell = f"time: {dcf} within days time: {'mean' if circular else mcf} over days"
    if dstat == "T":
        cell += " (within days: count of hours >= 1 mm)"
    how_month = {
        "MEAN": "the mean of its daily values",
        "MAX": "the largest of its daily values",
        "MIN": "the smallest of its daily values",
        "SUM": "the sum of its daily values",
    }[mstat]
    if circular:
        how_month = ("the angle of the mean of the daily unit vectors (circular mean; "
                     "plain averaging of angles would be wrong)")
    desc = (f"Two-step statistic. (1) Daily: {daily_long} [{daily_cell}], per UTC day from "
            f"hourly ERA5 (era5_gee_daily.py). (2) {F['adj'].capitalize()}: for each {F['period']} "
            f"(UTC days), {how_month}. Every day of the {F['unit']} is required: a missing daily "
            f"value gives a missing {F['adj']} value. Time stamp = {F['start']} (00:00 UTC), "
            f"forward: the value covers [{F['start']}, next {F['start']}), see time_bnds. In local "
            f"time west of Greenwich a UTC {F['unit']} starts the evening before (e.g. 21:00 at UTC-3).")
    cav = CAVEATS.get((product, dstat))
    if cav:
        desc += " Note: " + cav
    return long_name, cell, desc


# --------------------------------------------------------------------------- #
# Compute and write
# --------------------------------------------------------------------------- #
def monthly_values(da: xr.DataArray, mstat: str, circular: bool, rule: str = "MS") -> xr.DataArray:
    res = da.resample(time=rule)
    if circular:
        rad = np.deg2rad(da)
        s = np.sin(rad).resample(time=rule).mean(skipna=False)
        c = np.cos(rad).resample(time=rule).mean(skipna=False)
        out = (np.rad2deg(np.arctan2(s, c)) + 360.0) % 360.0
        return out.where(np.hypot(s, c) > 1e-6)      # opposite directions cancel: undefined
    return {"MEAN": res.mean, "MAX": res.max, "MIN": res.min, "SUM": res.sum}[mstat](skipna=False)


def decimals_for(cfg: Config, product: str) -> int:
    key = "SWVL" if product.startswith("SWVL") else product
    return int(cfg.decimals.get(key, 2))


def pick_encoding(cfg: Config, da: xr.DataArray, product: str, nt: int, ny: int, nx: int):
    """(variable encoding, description, max round-trip error); same rule as era5_gee_daily.py."""
    base = {"zlib": True, "complevel": 4, "shuffle": True, "_FillValue": np.float32(np.nan),
            "chunksizes": (nt, min(100, ny), min(100, nx)), "dtype": "float32"}
    dec = decimals_for(cfg, product)
    mode = cfg.compression
    if mode == "int16":
        vals = da.values
        lo, hi = float(np.nanmin(vals)), float(np.nanmax(vals))
        d = dec
        while (hi - lo) * 10 ** d > 65000 and d > 0:
            d -= 1
        if (hi - lo) * 10 ** d > 65000:
            log.warning("    %s: range %.1f..%.1f too wide for int16, writing float32 instead",
                        da.name, lo, hi)
            mode = "rounded"
        else:
            if d != dec:
                log.warning("    %s: precision reduced to %d decimals to fit int16 (range %.2f..%.2f)",
                            da.name, d, lo, hi)
            scale = 10.0 ** -d
            offset = round(((hi + lo) / 2) / scale) * scale
            enc = dict(base, dtype="int16", _FillValue=np.int16(-32768),
                       scale_factor=np.float32(scale), add_offset=np.float32(offset))
            return enc, f"int16, precision {scale:g}", scale / 2
    if mode == "rounded":
        return (dict(base, least_significant_digit=dec), f"float32 rounded to {dec} decimals",
                0.5 * 10 ** -dec)
    return base, "float32", 0.0


def build(cfg: Config, product: str, stat: str, year: int, src: Path, dst: Path,
          freq: str = "MONTHLY") -> str:
    F = FREQS[freq]
    mstat, dstat = split_stat(stat)
    with xr.open_dataset(src) as ds:
        dname = list(ds.data_vars)[0]
        da = ds[dname].astype("float64").load()
        dattrs, gattrs = dict(ds[dname].attrs), dict(ds.attrs)
    if gattrs.get("complete_year", "yes") != "yes":
        raise RuntimeError(f"{src.name}: daily file is not a complete year")
    times = pd.DatetimeIndex(da.time.values)
    counts = pd.Series(1, index=times).groupby(times.month).sum()
    for mon in range(1, 13):
        need = calendar.monthrange(year, mon)[1]
        if counts.get(mon, 0) != need:
            raise RuntimeError(f"{src.name}: month {mon} has {counts.get(mon, 0)} of {need} days")

    out_da = monthly_values(da, mstat, product == "WDA", F["rule"]).astype("float32")
    vname = f"{product.lower()}_{mstat.lower()}_d{dstat.lower()}"
    out_da.name = vname
    daily_long = dattrs.get("long_name", f"daily {dstat.lower()}")
    daily_cell = dattrs.get("cell_methods", "")
    long_name, cell, desc = texts(product, mstat, dstat, daily_long, daily_cell, freq)
    units = dattrs.get("units", "")
    if product == "PPT" and dstat == "T":
        units = "h"
    out_da.attrs = {"long_name": long_name, "units": units, "cell_methods": cell,
                    "description": desc}
    out = xr.Dataset({vname: out_da})
    starts = pd.DatetimeIndex(out.time.values)
    ends = starts + F["offset"]
    out["time_bnds"] = (("time", "nv"), np.stack([starts.values, ends.values], axis=1))
    out["time"].attrs = {"long_name": f"time (UTC {F['start']})", "bounds": "time_bnds"}
    out["latitude"].attrs = {"standard_name": "latitude", "units": "degrees_north"}
    out["longitude"].attrs = {"standard_name": "longitude", "units": "degrees_east"}
    out.attrs = {
        "title": f"ERA5 {long_name}, {F['adj']}, {cfg.extent_alias}",
        "source": f"{src.name} ({gattrs.get('source', 'ERA5 daily archive')})",
        "statistic": f"{freq}-{stat}: {F['adj']} {MONTHLY_WORDS[mstat][0]} (M) of the daily "
                     f"{DAILY_WORDS[dstat][0]} (D{dstat})",
        "time_convention": f"forward: time = {F['start']} 00:00 UTC; value covers "
                           f"[{F['start']}, next {F['start']}) (time_bnds)",
        "day_definition": gattrs.get("day_definition", "UTC day"),
        "grid": gattrs.get("grid", ""),
        "product": product, "year": year, "n_steps": 12 if freq == "MONTHLY" else 1,
        "days_per_month": " ".join(str(calendar.monthrange(year, m)[1]) for m in range(1, 13)),
        "created_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "history": f"era5_monthly.py from {src.name}",
        "Conventions": "CF-1.8",
    }
    nt, ny, nx = out[vname].shape
    venc, how_packed, tol = pick_encoding(cfg, out[vname], product, nt, ny, nx)
    out.attrs["compression"] = how_packed
    tunits = {"units": f"days since {EPOCH} 00:00:00", "calendar": "proleptic_gregorian",
              "dtype": "int32"}
    enc = {vname: venc, "time": tunits, "time_bnds": {**tunits, "_FillValue": None},
           "latitude": {"_FillValue": None}, "longitude": {"_FillValue": None}}
    dst.parent.mkdir(parents=True, exist_ok=True)
    part = dst.with_name(dst.name + ".part")
    out.to_netcdf(part, engine="netcdf4", encoding=enc)
    with xr.open_dataset(part) as chk:                             # read-back
        if chk[vname].shape != (nt, ny, nx):
            raise RuntimeError(f"{vname}: read-back shape {chk[vname].shape}")
        if not pd.DatetimeIndex(chk.time.values).equals(starts):
            raise RuntimeError(f"{vname}: read-back time axis differs")
        a, b = chk[vname].values.astype("float64"), out[vname].values.astype("float64")
        if not (np.isnan(a) == np.isnan(b)).all():
            raise RuntimeError(f"{vname}: NaN pattern changed on write")
        if tol > 0:
            err = np.nanmax(np.abs(a - b))
            if product == "WDA":                                    # 359.99 vs 0.00
                err = np.nanmax(np.minimum(np.abs(a - b), 360 - np.abs(a - b)))
            if err > tol * 1.05 + 1e-6:
                raise RuntimeError(f"{vname}: round-trip error {err} > {tol}")
    part.replace(dst)
    log.debug("    %s: min %.4g mean %.4g max %.4g", vname, float(out_da.min()),
              float(out_da.mean()), float(out_da.max()))
    return how_packed


# --------------------------------------------------------------------------- #
# Main
# --------------------------------------------------------------------------- #
def plan(cfg: Config, only: set | None):
    jobs = []
    for product, stats in cfg.products.items():
        if only and product not in only:
            continue
        for stat in stats:
            _, dstat = split_stat(stat)
            folder = cfg.archive_root / product / "DAILY"
            pat = re.compile(rf"COPERNICUS_ERA5_{product}_DAILY-{dstat}_{cfg.extent_alias}_(\d{{4}})\.nc$")
            found = sorted(int(m.group(1)) for p in folder.glob("*.nc") if (m := pat.match(p.name)))
            years = [y for y in (cfg.years or found) if y in found]
            for y in sorted(set(cfg.years or []) - set(found)):
                log.warning("%s %s %d: no daily file, skipped", product, stat, y)
            for freq in cfg.frequencies:
                for y in years:
                    jobs.append((product, stat, y, daily_path(cfg, product, dstat, y),
                                 monthly_path(cfg, product, stat, y, freq), freq))
    return jobs


def main() -> int:
    ap = argparse.ArgumentParser(description="Monthly and annual ERA5 statistics from the daily archive.")
    ap.add_argument("--config", type=Path, default=DEFAULT_CONFIG, help="settings JSON")
    ap.add_argument("--only", help="comma-separated products, e.g. TAS,PPT")
    ap.add_argument("--dry-run", action="store_true", help="plan only")
    args = ap.parse_args()
    try:
        cfg = load_config(args.config)
    except ValueError as exc:
        logging.basicConfig()
        log.error("%s", exc)
        return 2
    log_path = setup_logging(cfg.archive_root / "logs")
    log.info("settings %s; log %s", cfg.path.name, log_path)
    only = {p.strip().upper() for p in args.only.split(",")} if args.only else None
    jobs = plan(cfg, only)
    todo = [j for j in jobs if cfg.overwrite or not j[4].exists()
            or j[4].stat().st_mtime < j[3].stat().st_mtime]
    log.info("%d file(s) planned, %d up to date, %d to build", len(jobs), len(jobs) - len(todo), len(todo))
    if args.dry_run:
        for product, stat, y, src, dst, freq in todo[:20]:
            log.info("  %s -> %s", src.name, dst.name)
        return 0
    failed = 0
    t0 = time.perf_counter()
    try:
        for k, (product, stat, y, src, dst, freq) in enumerate(todo, 1):
            t = time.perf_counter()
            try:
                packed = build(cfg, product, stat, y, src, dst, freq)
                log.info("[%d/%d] %s (%.1f s, %s)", k, len(todo), dst.name, time.perf_counter() - t, packed)
            except Exception:
                failed += 1
                log.exception("[%d/%d] %s %s %d failed", k, len(todo), product, stat, y)
    except KeyboardInterrupt:
        log.error("interrupted")
        return 130
    log.info("done in %.0f s: %d written, %d failed", time.perf_counter() - t0, len(todo) - failed, failed)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
