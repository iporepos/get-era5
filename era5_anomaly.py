#!/usr/bin/env python3
"""
Normals and anomalies of the ERA5 monthly (and annual) statistics built by
era5_monthly.py (local, no Earth Engine). With "frequencies": ["MONTHLY", "ANNUAL"] the
annual files get the same treatment: one normal map (mean, std over the reference years)
in {VAR}/ANNUAL_NORMALS/ and anomalies in {VAR}/ANNUAL_ANOMALY-{A|R|Z}/, named
ANNUAL-{STAT}-... instead of MONTHLY-{STAT}-...

    python era5_anomaly.py                       # settings from era5_anomaly.local.json
    python era5_anomaly.py --config other.json   # another settings file
    python era5_anomaly.py --only AET            # some products only
    python era5_anomaly.py --dry-run             # plan only

For each configured monthly statistic (e.g. AET MONTHLY-SUM-DSUM):

1. Normals over the reference period (e.g. 1991-2020), per calendar month and cell:
   NORMAL-MEAN (mean) and NORMAL-STD (sample standard deviation, n-1). One file each,
   12 time steps, CF climatology convention (``climatology_bnds``):

     {VAR}/MONTHLY_NORMALS/COPERNICUS_ERA5_{VAR}_MONTHLY-{STAT}-NORMAL-{MEAN|STD}_{EXT}_{Y0}U{Y1}.nc

2. Anomalies of every year in the archive against those normals:

     A  absolute:      x - mean                       (units of the variable)
     R  relative:      100 * (x - mean) / mean        (%), only where mean >= min_normal
     Z  standardized:  (x - mean) / std               (1), only where std >= min_std

     {VAR}/MONTHLY_ANOMALY-{A|R|Z}/COPERNICUS_ERA5_{VAR}_MONTHLY-{STAT}-ANOMALY-{A|R|Z}_{EXT}_{YEAR}.nc

   Time stamps as the monthly files (forward: month start + ``time_bnds``).

Anomaly maps describe each cell. For an area (AOI) series, average the monthly VALUES
first and compute the anomaly of that series: the AOI mean of an A map equals it, but
the AOI mean of R or Z maps does not (R: cells weighted equally instead of by their
normal; Z: each cell scaled by its own spread, larger than the spread of the area mean).

Not here: SPI/SRI (rain, runoff) are built by era5_spi.py; circular normals of wind
direction (WDA) are not implemented yet.

Settings (era5_anomaly.local.json, not tracked; template era5_anomaly.example.json):

    archive_root : folder holding {VAR}/MONTHLY/ of one extent (required)
    extent_alias : extent name in the file names, e.g. "SA" (required)
    reference    : [first, last] year of the reference period (default [1991, 2020])
    overwrite    : true = rebuild files that exist (default false: rebuilt only when an
                   input is newer)
    compression  : "int16" (default) | "rounded" | "none"
    decimals     : decimals kept per product (A and normals), merged over the defaults
    min_normal   : per product, smallest |normal mean| for R, per month (default 0: any
                   non-zero); annual R uses 12 times this value
    min_std      : per product, smallest normal std for Z (default: 10**-decimals)
    frequencies  : ["MONTHLY"] (default) and/or "ANNUAL"
    products     : {"AET": {"SUM-DSUM": ["A", "R", "Z"]}, ...} (required); an empty list
                   builds the normals only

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
KNOWN_KEYS = {"archive_root", "extent_alias", "reference", "overwrite", "compression", "frequencies",
              "decimals", "min_normal", "min_std", "products"}
DEFAULT_DECIMALS = {"PPT": 2, "AET": 2, "PET": 2, "Q": 2, "WDS": 2, "WDA": 2, "SWVL": 4, "TAS": 2}
KIND_DECIMALS = {"R": 1, "Z": 2}           # A and normals use the product's decimals
KINDS = ("A", "R", "Z")
# R needs a true zero: not for temperatures (degC)
NO_R = {"TAS"}
NOT_YET = {"WDA": "circular normals of wind direction are not implemented yet"}

# period words: (adjective, period, time-start word, steps per year)
FREQ_WORDS = {"MONTHLY": ("monthly", "calendar month", "month start", 12),
              "ANNUAL": ("annual", "calendar year", "year start", 1)}

log = logging.getLogger("era5_anomaly")


# --------------------------------------------------------------------------- #
# Settings
# --------------------------------------------------------------------------- #
@dataclass
class Config:
    path: Path
    archive_root: Path
    extent_alias: str
    reference: tuple
    overwrite: bool
    compression: str
    decimals: dict
    min_normal: dict
    min_std: dict
    products: dict
    frequencies: list


def load_config(path: Path) -> Config:
    if not path.exists():
        raise ValueError(f"settings file not found: {path}\n"
                         "Copy era5_anomaly.example.json to era5_anomaly.local.json and fill it in.")
    with open(path, "r", encoding="utf-8") as f:
        raw = json.load(f)
    missing = [k for k in ("archive_root", "extent_alias", "products") if k not in raw]
    if missing:
        raise ValueError(f"{path.name}: missing key(s) {missing}")
    ignored = set(raw) - KNOWN_KEYS
    if ignored:
        log.warning("settings keys ignored: %s", ", ".join(sorted(ignored)))
    ref = raw.get("reference", [1991, 2020])
    if not (isinstance(ref, list) and len(ref) == 2 and all(isinstance(y, int) for y in ref)
            and ref[0] < ref[1]):
        raise ValueError("'reference' must be [first, last], e.g. [1991, 2020]")
    compression = raw.get("compression", "int16")
    if compression not in COMPRESSION_MODES:
        raise ValueError(f"'compression' must be one of {COMPRESSION_MODES}")
    products = {}
    for p, stats in raw["products"].items():
        p = str(p).upper()
        if p in NOT_YET:
            raise ValueError(f"{p}: {NOT_YET[p]}")
        if not isinstance(stats, dict):
            raise ValueError(f"{p}: expected {{\"<STAT>\": [kinds]}}, e.g. {{\"SUM-DSUM\": [\"A\", \"R\"]}}")
        products[p] = {}
        for stat, kinds in stats.items():
            kinds = [str(k).upper() for k in kinds]
            bad = [k for k in kinds if k not in KINDS]
            if bad:
                raise ValueError(f"{p} {stat}: unknown anomaly kind(s) {bad}; allowed {KINDS} "
                                 "(SPI/SRI not implemented yet)")
            if "R" in kinds and p in NO_R:
                raise ValueError(f"{p} {stat}: R (relative) needs a true zero; not for {p}")
            products[p][str(stat).upper()] = kinds
    freqs = [str(f).upper() for f in raw.get("frequencies", ["MONTHLY"])]
    if not freqs or any(f not in FREQ_WORDS for f in freqs):
        raise ValueError(f"'frequencies' must be a list of {sorted(FREQ_WORDS)}")
    return Config(path=path, archive_root=Path(raw["archive_root"]), frequencies=freqs,
                  extent_alias=str(raw["extent_alias"]).upper(), reference=tuple(ref),
                  overwrite=bool(raw.get("overwrite", False)), compression=compression,
                  decimals={**DEFAULT_DECIMALS, **raw.get("decimals", {})},
                  min_normal={str(k).upper(): float(v) for k, v in raw.get("min_normal", {}).items()},
                  min_std={str(k).upper(): float(v) for k, v in raw.get("min_std", {}).items()},
                  products=products)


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
    path = log_dir / f"era5_anomaly_{stamp}.log"
    fh = logging.FileHandler(path, encoding="utf-8")
    fh.setLevel(logging.DEBUG)
    fh.setFormatter(fmt)
    root.addHandler(fh)
    return path


# --------------------------------------------------------------------------- #
# Paths
# --------------------------------------------------------------------------- #
def monthly_path(cfg, product, stat, year, freq="MONTHLY"):
    return (cfg.archive_root / product / freq
            / f"COPERNICUS_ERA5_{product}_{freq}-{stat}_{cfg.extent_alias}_{year}.nc")


def normal_path(cfg, product, stat, what, freq="MONTHLY"):
    y0, y1 = cfg.reference
    return (cfg.archive_root / product / f"{freq}_NORMALS"
            / f"COPERNICUS_ERA5_{product}_{freq}-{stat}-NORMAL-{what}_{cfg.extent_alias}_{y0}U{y1}.nc")


def anomaly_path(cfg, product, stat, kind, year, freq="MONTHLY"):
    return (cfg.archive_root / product / f"{freq}_ANOMALY-{kind}"
            / f"COPERNICUS_ERA5_{product}_{freq}-{stat}-ANOMALY-{kind}_{cfg.extent_alias}_{year}.nc")


def monthly_years(cfg, product, stat, freq="MONTHLY"):
    folder = cfg.archive_root / product / freq
    pat = re.compile(rf"COPERNICUS_ERA5_{product}_{freq}-{re.escape(stat)}_{cfg.extent_alias}_(\d{{4}})\.nc$")
    return sorted(int(m.group(1)) for p in folder.glob("*.nc") if (m := pat.match(p.name)))


def stale(dst: Path, sources: list[Path], overwrite: bool) -> bool:
    if overwrite or not dst.exists():
        return True
    t = dst.stat().st_mtime
    return any(s.stat().st_mtime > t for s in sources)


# --------------------------------------------------------------------------- #
# Writing (same packing rule as era5_gee_daily.py / era5_monthly.py)
# --------------------------------------------------------------------------- #
def pick_encoding(compression, decimals, da, nt, ny, nx):
    base = {"zlib": True, "complevel": 4, "shuffle": True, "_FillValue": np.float32(np.nan),
            "chunksizes": (nt, min(100, ny), min(100, nx)), "dtype": "float32"}
    mode = compression
    if mode == "int16":
        vals = da.values
        if not np.isfinite(vals).any():
            raise RuntimeError(f"{da.name}: no finite values")
        lo, hi = float(np.nanmin(vals)), float(np.nanmax(vals))
        d = decimals
        while (hi - lo) * 10 ** d > 65000 and d > 0:
            d -= 1
        if (hi - lo) * 10 ** d > 65000:
            log.warning("    %s: range %.1f..%.1f too wide for int16, writing float32 instead",
                        da.name, lo, hi)
            mode = "rounded"
        else:
            if d != decimals:
                log.warning("    %s: precision reduced to %d decimals to fit int16 (range %.2f..%.2f)",
                            da.name, d, lo, hi)
            scale = 10.0 ** -d
            offset = round(((hi + lo) / 2) / scale) * scale
            enc = dict(base, dtype="int16", _FillValue=np.int16(-32768),
                       scale_factor=np.float32(scale), add_offset=np.float32(offset))
            return enc, f"int16, precision {scale:g}", scale / 2
    if mode == "rounded":
        return (dict(base, least_significant_digit=decimals),
                f"float32 rounded to {decimals} decimals", 0.5 * 10 ** -decimals)
    return base, "float32", 0.0


def write_verified(out: xr.Dataset, vname: str, path: Path, compression: str, decimals: int,
                   bounds: str) -> str:
    nt, ny, nx = out[vname].shape
    venc, packed, tol = pick_encoding(compression, decimals, out[vname], nt, ny, nx)
    out.attrs["compression"] = packed
    tunits = {"units": f"days since {EPOCH} 00:00:00", "calendar": "proleptic_gregorian",
              "dtype": "int32"}
    enc = {vname: venc, "time": tunits, bounds: {**tunits, "_FillValue": None},
           "latitude": {"_FillValue": None}, "longitude": {"_FillValue": None}}
    path.parent.mkdir(parents=True, exist_ok=True)
    part = path.with_name(path.name + ".part")
    out.to_netcdf(part, engine="netcdf4", encoding=enc)
    with xr.open_dataset(part) as chk:
        a, b = chk[vname].values.astype("float64"), out[vname].values.astype("float64")
        if a.shape != b.shape:
            raise RuntimeError(f"{vname}: read-back shape {a.shape} != {b.shape}")
        if not pd.DatetimeIndex(chk.time.values).equals(pd.DatetimeIndex(out.time.values)):
            raise RuntimeError(f"{vname}: read-back time axis differs")
        if not (np.isnan(a) == np.isnan(b)).all():
            raise RuntimeError(f"{vname}: NaN pattern changed on write")
        if tol > 0:
            err = np.nanmax(np.abs(a - b))
            if err > tol * 1.05 + 1e-6:
                raise RuntimeError(f"{vname}: round-trip error {err} > {tol}")
    part.replace(path)
    return packed


def common_attrs(out: xr.Dataset, src_attrs: dict):
    out["latitude"].attrs = {"standard_name": "latitude", "units": "degrees_north"}
    out["longitude"].attrs = {"standard_name": "longitude", "units": "degrees_east"}
    return {"grid": src_attrs.get("grid", ""), "day_definition": src_attrs.get("day_definition", ""),
            "created_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "Conventions": "CF-1.8"}


# --------------------------------------------------------------------------- #
# Normals
# --------------------------------------------------------------------------- #
def build_normals(cfg, product, stat, ref_files, freq="MONTHLY"):
    adj, period, _, steps = FREQ_WORDS[freq]
    y0, y1 = cfg.reference
    arrs, vattrs, gattrs = [], {}, {}
    for f in ref_files:
        with xr.open_dataset(f) as ds:
            v = list(ds.data_vars)
            vname = [n for n in v if n != "time_bnds"][0]
            arrs.append(ds[vname].astype("float64").load())
            vattrs, gattrs = dict(ds[vname].attrs), dict(ds.attrs)
    da = xr.concat(arrs, "time")
    n = da.time.size
    if n != steps * (y1 - y0 + 1):
        raise RuntimeError(f"{product} {stat}: {n} values in the reference period, "
                           f"expected {steps * (y1 - y0 + 1)}")
    g = da.groupby("time.month")          # annual files are all stamped January: one group
    mean, std = g.mean(skipna=False), g.std(ddof=1, skipna=False)
    months = [int(m) for m in mean.month.values]
    starts = pd.DatetimeIndex([f"{y0}-{m:02d}-01" for m in months])
    # CF climatology bounds: [first period start in y0, end of the same period in y1)
    off = pd.offsets.MonthBegin(1) if freq == "MONTHLY" else pd.offsets.YearBegin(1)
    ends = pd.DatetimeIndex([f"{y1}-{m:02d}-01" for m in months]) + off
    bnds = np.stack([starts.values, ends.values], axis=1)
    base_long = vattrs.get("long_name", f"{product} {stat}")
    base_cell = vattrs.get("cell_methods", "")
    units = vattrs.get("units", "")
    written = {}
    for what, arr, word, cf in (("MEAN", mean, "mean", "mean"),
                                ("STD", std, "standard deviation", "standard_deviation")):
        vname = f"{product.lower()}_{stat.lower().replace('-', '_')}_normal_{what.lower()}"
        out_da = arr.rename(month="time").assign_coords(time=starts).astype("float32")
        out_da.name = vname
        out_da.attrs = {
            "long_name": f"normal ({word} over {y0}-{y1}) of the {base_long}",
            "units": units,
            "cell_methods": f"{base_cell} time: {cf} over years".strip(),
            "description": (
                f"{word.capitalize()} of the {adj} values ({period}) over the reference period "
                f"{y0}-{y1} ({y1 - y0 + 1} values per cell"
                f"{' and month' if freq == 'MONTHLY' else ''}"
                f"{', sample standard deviation (n-1)' if what == 'STD' else ''}). "
                + ("Time step k = calendar month k; " if freq == "MONTHLY" else "")
                + f"climatology_bnds gives the period it summarizes. {adj.capitalize()} values: "
                f"{vattrs.get('description', '')}"),
        }
        out = xr.Dataset({vname: out_da})
        out["climatology_bnds"] = (("time", "nv"), bnds)
        out["time"].attrs = {"long_name": f"time ({period} of the climatology; year = "
                                          "first reference year)", "climatology": "climatology_bnds"}
        out.attrs = {
            "title": f"ERA5 {out_da.attrs['long_name']}, {cfg.extent_alias}",
            "source": ", ".join(f.name for f in (ref_files[0], ref_files[-1])) + f" ({len(ref_files)} files)",
            "statistic": f"{freq}-{stat}-NORMAL-{what}",
            "reference_period": f"{y0}-{y1}",
            "product": product, **common_attrs(out, gattrs),
            "history": f"era5_anomaly.py from {len(ref_files)} {adj} files",
        }
        path = normal_path(cfg, product, stat, what, freq)
        written[what] = (path, write_verified(out, vname, path, cfg.compression,
                                              int(cfg.decimals.get("SWVL" if product.startswith("SWVL") else product, 2)),
                                              "climatology_bnds"))
    return mean, std, written


# --------------------------------------------------------------------------- #
# Anomalies
# --------------------------------------------------------------------------- #
ANOM_TEXT = {
    "A": ("absolute anomaly", "x - normal_mean", None),
    "R": ("relative anomaly", "100 * (x - normal_mean) / normal_mean", "%"),
    "Z": ("standardized anomaly (z-score)", "(x - normal_mean) / normal_std", "1"),
}


def build_anomalies(cfg, product, stat, kinds, year, src, mean, std, freq="MONTHLY"):
    adj, period, tstart, _ = FREQ_WORDS[freq]
    y0, y1 = cfg.reference
    with xr.open_dataset(src) as ds:
        vname0 = [n for n in ds.data_vars if n != "time_bnds"][0]
        x = ds[vname0].astype("float64").load()
        tb = ds["time_bnds"].load()
        vattrs, gattrs = dict(ds[vname0].attrs), dict(ds.attrs)
    months = x.time.dt.month
    mu = mean.sel(month=months).drop_vars("month")
    sd = std.sel(month=months).drop_vars("month")
    dec_prod = int(cfg.decimals.get("SWVL" if product.startswith("SWVL") else product, 2))
    # min_normal is set per month; annual totals are ~12 months of it
    min_normal = cfg.min_normal.get(product, 0.0) * (12 if freq == "ANNUAL" else 1)
    min_std = cfg.min_std.get(product, 10.0 ** -dec_prod)
    out_files = []
    for kind in kinds:
        word, formula, units = ANOM_TEXT[kind]
        if kind == "A":
            val = x - mu
        elif kind == "R":
            ok = np.abs(mu) >= max(min_normal, 1e-12)
            val = (100.0 * (x - mu) / mu).where(ok)
        else:
            val = ((x - mu) / sd).where(sd >= min_std)
        vname = f"{product.lower()}_{stat.lower().replace('-', '_')}_anomaly_{kind.lower()}"
        val = val.astype("float32")
        val.name = vname
        mask_note = {
            "A": "",
            "R": f" Missing where |normal mean| < {min_normal:g} {vattrs.get('units', '')} (ratio unstable).",
            "Z": f" Missing where normal std < {min_std:g} {vattrs.get('units', '')} (no variability).",
        }[kind]
        val.attrs = {
            "long_name": f"{word} of the {vattrs.get('long_name', stat)} (reference {y0}-{y1})",
            "units": units or vattrs.get("units", ""),
            "description": (
                f"{word.capitalize()} = {formula}, with {'the normal of the same calendar month' if freq == 'MONTHLY' else 'the annual normal'} "
                f"over {y0}-{y1} (files *-NORMAL-MEAN / *-NORMAL-STD).{mask_note} Describes each "
                f"cell: for an area series, average the monthly values first and compute the "
                f"anomaly of that series (the area mean of R or Z maps is not the R or Z of the "
                f"area). Monthly values: {vattrs.get('description', '')}"),
        }
        out = xr.Dataset({vname: val})
        out["time_bnds"] = tb
        out["time"].attrs = {"long_name": f"time (UTC {tstart})", "bounds": "time_bnds"}
        out.attrs = {
            "title": f"ERA5 {val.attrs['long_name']}, {adj}, {cfg.extent_alias}",
            "source": f"{src.name}; normals {normal_path(cfg, product, stat, 'MEAN', freq).name}"
                      + (f", {normal_path(cfg, product, stat, 'STD', freq).name}" if kind == "Z" else ""),
            "statistic": f"{freq}-{stat}-ANOMALY-{kind}",
            "reference_period": f"{y0}-{y1}",
            "time_convention": gattrs.get("time_convention", ""),
            "product": product, "year": year, **common_attrs(out, gattrs),
            "history": f"era5_anomaly.py from {src.name}",
        }
        dec = KIND_DECIMALS.get(kind, dec_prod)
        dst = anomaly_path(cfg, product, stat, kind, year, freq)
        packed = write_verified(out, vname, dst, cfg.compression, dec, "time_bnds")
        out_files.append((dst, packed))
    return out_files


# --------------------------------------------------------------------------- #
# Main
# --------------------------------------------------------------------------- #
def main() -> int:
    ap = argparse.ArgumentParser(description="Monthly normals and anomalies of ERA5 monthly statistics.")
    ap.add_argument("--config", type=Path, default=DEFAULT_CONFIG, help="settings JSON")
    ap.add_argument("--only", help="comma-separated products, e.g. AET,TAS")
    ap.add_argument("--dry-run", action="store_true", help="plan only")
    args = ap.parse_args()
    try:
        cfg = load_config(args.config)
    except ValueError as exc:
        logging.basicConfig()
        log.error("%s", exc)
        return 2
    log_path = setup_logging(cfg.archive_root / "logs")
    log.info("settings %s; reference %d-%d; log %s", cfg.path.name, *cfg.reference, log_path)
    only = {p.strip().upper() for p in args.only.split(",")} if args.only else None
    y0, y1 = cfg.reference
    failed = written = 0
    t0 = time.perf_counter()
    try:
        for product, stats in cfg.products.items():
            if only and product not in only:
                continue
            for freq, stat, kinds in [(f, s, k) for f in cfg.frequencies for s, k in stats.items()]:
                years = monthly_years(cfg, product, stat, freq)
                ref_years = list(range(y0, y1 + 1))
                missing = [y for y in ref_years if y not in years]
                if missing:
                    log.error("%s %s %s: reference years without a file: %s", product, freq, stat, missing)
                    failed += 1
                    continue
                ref_files = [monthly_path(cfg, product, stat, y, freq) for y in ref_years]
                npaths = [normal_path(cfg, product, stat, w, freq) for w in ("MEAN", "STD")]
                todo_years = [y for y in years
                              if any(stale(anomaly_path(cfg, product, stat, k, y, freq),
                                           [monthly_path(cfg, product, stat, y, freq), *npaths], cfg.overwrite)
                                     for k in kinds)]
                rebuild_normals = any(stale(p, ref_files, cfg.overwrite) for p in npaths)
                log.info("%s %s %s: normals %s; anomalies %s for %d of %d year(s)", product, freq, stat,
                         "to build" if rebuild_normals else "up to date",
                         "/".join(kinds) or "none",
                         len(years) if rebuild_normals else len(todo_years), len(years))
                if args.dry_run:
                    continue
                t = time.perf_counter()
                try:
                    if rebuild_normals:
                        mean, std, info = build_normals(cfg, product, stat, ref_files, freq)
                        for what, (p, packed) in info.items():
                            log.info("  %s (%s)", p.name, packed)
                        written += 2
                        todo_years = years                       # new normals: all anomalies
                    else:
                        with xr.open_dataset(npaths[0]) as a, xr.open_dataset(npaths[1]) as b:
                            va = [n for n in a.data_vars if n != "climatology_bnds"][0]
                            vb = [n for n in b.data_vars if n != "climatology_bnds"][0]
                            mean = a[va].astype("float64").load().assign_coords(
                                month=("time", a.time.dt.month.values)).swap_dims(time="month").drop_vars("time")
                            std = b[vb].astype("float64").load().assign_coords(
                                month=("time", b.time.dt.month.values)).swap_dims(time="month").drop_vars("time")
                except Exception:
                    failed += 1
                    log.exception("%s %s: normals failed", product, stat)
                    continue
                for k, y in enumerate(todo_years, 1):
                    if not kinds:
                        break
                    try:
                        outs = build_anomalies(cfg, product, stat, kinds, y,
                                               monthly_path(cfg, product, stat, y, freq), mean, std, freq)
                        written += len(outs)
                        log.debug("  %d: %s", y, ", ".join(f"{p.name} ({pk})" for p, pk in outs))
                    except Exception:
                        failed += 1
                        log.exception("  %s %s %d: anomalies failed", product, stat, y)
                log.info("  %s %s %s done in %.1f s", product, freq, stat, time.perf_counter() - t)
    except KeyboardInterrupt:
        log.error("interrupted")
        return 130
    log.info("done in %.0f s: %d file(s) written, %d failure(s)", time.perf_counter() - t0, written, failed)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
