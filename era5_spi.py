#!/usr/bin/env python3
"""
Standardized indices of monthly totals: SPI (precipitation, PPT) and SRI (runoff, Q),
from the monthly files built by era5_monthly.py (local, no Earth Engine).

    python era5_spi.py                       # settings from era5_spi.local.json
    python era5_spi.py --config other.json   # another settings file
    python era5_spi.py --only PPT            # some products only
    python era5_spi.py --dry-run             # plan only

Method (McKee et al. 1993; WMO-No. 1090, 2012), per cell, calendar month and window:

1. accumulation: totals over the last N months (N = 1, 3, 6, 12) ending in that month;
   a window that needs a month before the first one in the archive is missing;
2. fit over the reference period (e.g. 1991-2020): probability of zero q = share of zero
   totals; gamma distribution of the non-zero totals by maximum likelihood (Thom's
   approximation: A = ln(mean) - mean(ln x), shape = (1 + sqrt(1 + 4A/3)) / 4A,
   scale = mean / shape);
3. index: H(x) = q + (1 - q) G(x), with H(0) = q; index = inverse standard normal of H,
   H clipped to the probabilities of -clip..+clip (default 3.09), so one unprecedented
   value cannot become infinite. Missing where the reference has fewer than
   ``min_nonzero`` non-zero totals (default 10 of 30) or no variability.

The index of a cell is a z-score with the meaning a Z anomaly cannot have for skewed,
zero-bounded totals: -2 is as rare (about 2.3 %) in every climate and month.

Time stamps: an index is stamped with the month its window ENDS in (as every SPI product,
e.g. CHIRPS SPI), and ``time_bnds`` give the whole window, forward:
SPI-3 at 2024-05-01 covers [2024-03-01, 2024-06-01).

Outputs (one file per year, 12 time steps), and the fitted parameters (12 calendar
months, CF climatology) to reproduce or extend the series:

  {VAR}/MONTHLY_{SPI|SRI}-{NN}M/COPERNICUS_ERA5_{VAR}_MONTHLY-{STAT}-{SPI|SRI}-{NN}M_{EXT}_{YEAR}.nc
  {VAR}/MONTHLY_{SPI|SRI}-PARAMS/COPERNICUS_ERA5_{VAR}_MONTHLY-{STAT}-{SPI|SRI}-{NN}M-{SHAPE|SCALE|PZERO}_{EXT}_{Y0}U{Y1}.nc

Area series: average the monthly totals over the area first and compute the index of
that series (its own fit); the area mean of index maps is not an index.

Settings (era5_spi.local.json, not tracked; template era5_spi.example.json):

    archive_root : folder holding {VAR}/MONTHLY/ of one extent (required)
    extent_alias : extent name in the file names (required)
    reference    : [first, last] reference years (default [1991, 2020])
    windows      : accumulation windows in months (default [1, 3, 6, 12])
    min_nonzero  : fewest non-zero reference totals for a fit (default 10)
    clip         : |index| cap in standard deviations (default 3.09)
    overwrite    : true = rebuild everything (default false: rebuilt when a monthly
                   file is newer than the outputs)
    products     : {"PPT": "SUM-DSUM", "Q": "SUM-DSUM"} (required)

Exit codes: 0 ok, 1 some products failed, 2 settings error, 130 interrupted.
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import logging
import re
import sys
import time
import warnings
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from scipy.special import gammainc, ndtr, ndtri

DEFAULT_CONFIG = Path(__file__).resolve().with_name(Path(__file__).stem + ".local.json")
EPOCH = "1950-01-01"
INDEX = {"PPT": ("SPI", "Standardized Precipitation Index"),
         "Q": ("SRI", "Standardized Runoff Index")}
KNOWN_KEYS = {"archive_root", "extent_alias", "reference", "windows", "min_nonzero", "clip",
              "overwrite", "products"}

log = logging.getLogger("era5_spi")


@dataclass
class Config:
    path: Path
    archive_root: Path
    extent_alias: str
    reference: tuple
    windows: list
    min_nonzero: int
    clip: float
    overwrite: bool
    products: dict


def load_config(path: Path) -> Config:
    if not path.exists():
        raise ValueError(f"settings file not found: {path}\n"
                         "Copy era5_spi.example.json to era5_spi.local.json and fill it in.")
    with open(path, "r", encoding="utf-8") as f:
        raw = json.load(f)
    missing = [k for k in ("archive_root", "extent_alias", "products") if k not in raw]
    if missing:
        raise ValueError(f"{path.name}: missing key(s) {missing}")
    ignored = set(raw) - KNOWN_KEYS
    if ignored:
        log.warning("settings keys ignored: %s", ", ".join(sorted(ignored)))
    ref = raw.get("reference", [1991, 2020])
    if not (isinstance(ref, list) and len(ref) == 2 and ref[0] < ref[1]):
        raise ValueError("'reference' must be [first, last], e.g. [1991, 2020]")
    windows = sorted({int(w) for w in raw.get("windows", [1, 3, 6, 12])})
    if not windows or min(windows) < 1 or max(windows) > 48:
        raise ValueError("'windows' must be months between 1 and 48")
    products = {str(k).upper(): str(v).upper() for k, v in raw["products"].items()}
    for p in products:
        if p not in INDEX:
            raise ValueError(f"{p}: no standardized index defined (known: {sorted(INDEX)})")
    return Config(path=path, archive_root=Path(raw["archive_root"]),
                  extent_alias=str(raw["extent_alias"]).upper(), reference=tuple(ref),
                  windows=windows, min_nonzero=int(raw.get("min_nonzero", 10)),
                  clip=float(raw.get("clip", 3.09)), overwrite=bool(raw.get("overwrite", False)),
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
    path = log_dir / f"era5_spi_{stamp}.log"
    fh = logging.FileHandler(path, encoding="utf-8")
    fh.setLevel(logging.DEBUG)
    fh.setFormatter(fmt)
    root.addHandler(fh)
    return path


# --------------------------------------------------------------------------- #
# Paths
# --------------------------------------------------------------------------- #
def monthly_path(cfg, product, stat, year):
    return (cfg.archive_root / product / "MONTHLY"
            / f"COPERNICUS_ERA5_{product}_MONTHLY-{stat}_{cfg.extent_alias}_{year}.nc")


def index_path(cfg, product, stat, w, year):
    code = INDEX[product][0]
    return (cfg.archive_root / product / f"MONTHLY_{code}-{w:02d}M"
            / f"COPERNICUS_ERA5_{product}_MONTHLY-{stat}-{code}-{w:02d}M_{cfg.extent_alias}_{year}.nc")


def param_path(cfg, product, stat, w, what):
    code = INDEX[product][0]
    y0, y1 = cfg.reference
    return (cfg.archive_root / product / f"MONTHLY_{code}-PARAMS"
            / f"COPERNICUS_ERA5_{product}_MONTHLY-{stat}-{code}-{w:02d}M-{what}_{cfg.extent_alias}_{y0}U{y1}.nc")


def monthly_years(cfg, product, stat):
    folder = cfg.archive_root / product / "MONTHLY"
    pat = re.compile(rf"COPERNICUS_ERA5_{product}_MONTHLY-{re.escape(stat)}_{cfg.extent_alias}_(\d{{4}})\.nc$")
    return sorted(int(m.group(1)) for p in folder.glob("*.nc") if (m := pat.match(p.name)))


# --------------------------------------------------------------------------- #
# Fit and transform
# --------------------------------------------------------------------------- #
def fit_gamma(ref: np.ndarray, min_nonzero: int):
    """ref: (n_years, ny, nx) totals of one calendar month and window.
    Returns shape, scale, q (probability of zero); NaN where no valid fit."""
    valid = np.isfinite(ref)
    n = valid.sum(0)
    pos = valid & (ref > 0)
    npos = pos.sum(0)
    q = np.where(n > 0, (n - npos) / np.maximum(n, 1), np.nan)
    xp = np.where(pos, ref, np.nan)
    with np.errstate(divide="ignore", invalid="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)       # all-zero cells: empty slices
        mean = np.nanmean(xp, 0)
        A = np.log(mean) - np.nanmean(np.log(xp), 0)
        shape = (1.0 + np.sqrt(1.0 + 4.0 * A / 3.0)) / (4.0 * A)
        scale = mean / shape
    ok = (npos >= min_nonzero) & np.isfinite(shape) & np.isfinite(scale) & (A > 1e-9) \
        & (n == ref.shape[0])
    nan = np.full(shape.shape, np.nan)
    return np.where(ok, shape, nan), np.where(ok, scale, nan), np.where(ok, q, nan)


def to_index(x: np.ndarray, shape, scale, q, clip: float) -> np.ndarray:
    """x: (k, ny, nx) totals of one calendar month and window, against its fit."""
    with np.errstate(invalid="ignore", divide="ignore"):
        g = gammainc(shape, np.where(x > 0, x, 0.0) / scale)   # regularized lower gamma = CDF
        H = np.where(x > 0, q + (1.0 - q) * g, q)
        lo, hi = ndtr(-clip), ndtr(clip)
        z = ndtri(np.clip(H, lo, hi))
    return np.where(np.isfinite(x) & np.isfinite(shape), z, np.nan)


# --------------------------------------------------------------------------- #
# Writing
# --------------------------------------------------------------------------- #
def tunits():
    return {"units": f"days since {EPOCH} 00:00:00", "calendar": "proleptic_gregorian", "dtype": "int32"}


def write_verified(out: xr.Dataset, vname: str, path: Path, bounds: str, int16_decimals: int | None):
    nt, ny, nx = out[vname].shape
    venc = {"zlib": True, "complevel": 4, "shuffle": True, "_FillValue": np.float32(np.nan),
            "chunksizes": (nt, min(100, ny), min(100, nx)), "dtype": "float32"}
    tol, packed = 0.0, "float32"
    if int16_decimals is not None:                     # index values: fixed, small range
        scale = 10.0 ** -int16_decimals
        venc.update(dtype="int16", _FillValue=np.int16(-32768),
                    scale_factor=np.float32(scale), add_offset=np.float32(0.0))
        tol, packed = scale / 2, f"int16, precision {scale:g}"
    out.attrs["compression"] = packed
    enc = {vname: venc, "time": tunits(), bounds: {**tunits(), "_FillValue": None},
           "latitude": {"_FillValue": None}, "longitude": {"_FillValue": None}}
    path.parent.mkdir(parents=True, exist_ok=True)
    part = path.with_name(path.name + ".part")
    out.to_netcdf(part, engine="netcdf4", encoding=enc)
    with xr.open_dataset(part) as chk:
        a, b = chk[vname].values.astype("float64"), out[vname].values.astype("float64")
        if a.shape != b.shape or not (np.isnan(a) == np.isnan(b)).all():
            raise RuntimeError(f"{vname}: read-back shape or NaN pattern differs")
        err = np.nanmax(np.abs(a - b)) if np.isfinite(b).any() else 0.0
        if err > tol * 1.05 + 1e-6:
            raise RuntimeError(f"{vname}: round-trip error {err} > {tol}")
    part.replace(path)
    return packed


def geo_attrs(out):
    out["latitude"].attrs = {"standard_name": "latitude", "units": "degrees_north"}
    out["longitude"].attrs = {"standard_name": "longitude", "units": "degrees_east"}


# --------------------------------------------------------------------------- #
# One product
# --------------------------------------------------------------------------- #
def run_product(cfg: Config, product: str, stat: str, dry: bool) -> int:
    code, full = INDEX[product]
    y0, y1 = cfg.reference
    years = monthly_years(cfg, product, stat)
    if not years:
        raise RuntimeError(f"{product} {stat}: no monthly files")
    gaps = sorted(set(range(years[0], years[-1] + 1)) - set(years))
    if gaps:
        raise RuntimeError(f"{product} {stat}: monthly series has gaps: {gaps[:10]}")
    if y0 < years[0] or y1 > years[-1]:
        raise RuntimeError(f"{product} {stat}: reference {y0}-{y1} outside the series {years[0]}-{years[-1]}")
    srcs = [monthly_path(cfg, product, stat, y) for y in years]
    newest = max(p.stat().st_mtime for p in srcs)
    todo = [w for w in cfg.windows
            if cfg.overwrite or any(not index_path(cfg, product, stat, w, y).exists()
                                    or index_path(cfg, product, stat, w, y).stat().st_mtime < newest
                                    for y in years)]
    log.info("%s %s: %s for windows %s (%d years); %s", product, stat, code,
             cfg.windows, len(years), f"to build: {todo}" if todo else "up to date")
    if dry or not todo:
        return 0

    das, vattrs, gattrs = [], {}, {}
    for p in srcs:
        with xr.open_dataset(p) as ds:
            v = [n for n in ds.data_vars if n != "time_bnds"][0]
            das.append(ds[v].astype("float64").load())
            vattrs, gattrs = dict(ds[v].attrs), dict(ds.attrs)
    x = xr.concat(das, "time")
    if (x < -0.01).any():                                   # more than int16 rounding (mm)
        log.warning("  negative monthly totals found (min %.3f); set to 0", float(x.min()))
    x = x.clip(min=0)
    times = pd.DatetimeIndex(x.time.values)
    vals = x.values                                           # (T, ny, nx)
    T = vals.shape[0]
    month = times.month.values
    year = times.year.values
    units = vattrs.get("units", "mm")
    written = 0
    for w in todo:
        t = time.perf_counter()
        # running sum over the last w months (NaN for the first w-1 months)
        cs = np.cumsum(np.nan_to_num(vals), axis=0)
        acc = np.full_like(vals, np.nan)
        acc[w - 1:] = cs[w - 1:] - np.concatenate([np.zeros((1,) + vals.shape[1:]), cs[:-w]])[: T - w + 1]
        nanw = np.isnan(vals).astype(np.int32).cumsum(0)      # any NaN inside a window -> NaN
        bad = np.zeros_like(nanw, dtype=bool)
        bad[w - 1:] = (nanw[w - 1:] - np.concatenate([np.zeros((1,) + vals.shape[1:], np.int32), nanw[:-w]])[: T - w + 1]) > 0
        acc[bad] = np.nan
        acc[acc < 0] = 0.0                                    # cumsum round-off
        idx = np.full_like(vals, np.nan)
        params = {k: np.full((12,) + vals.shape[1:], np.nan) for k in ("SHAPE", "SCALE", "PZERO")}
        for m in range(1, 13):
            sel = month == m
            ref = sel & (year >= y0) & (year <= y1)
            shp, scl, q = fit_gamma(acc[ref], cfg.min_nonzero)
            params["SHAPE"][m - 1], params["SCALE"][m - 1], params["PZERO"][m - 1] = shp, scl, q
            idx[sel] = to_index(acc[sel], shp, scl, q, cfg.clip)
        win_txt = "month" if w == 1 else f"{w} months"
        desc = (f"{full} ({code}-{w}): monthly totals ({vattrs.get('long_name', stat)}) accumulated "
                f"over the {win_txt} ending in the stamped month, transformed to a standard normal "
                f"value through the distribution of the same calendar month over {y0}-{y1}: "
                f"probability of zero q plus a gamma distribution of the non-zero totals "
                f"(maximum likelihood, Thom's approximation); H = q + (1-q) G(x), index = "
                f"inverse normal of H, capped at +-{cfg.clip:g}. Missing where the reference has "
                f"fewer than {cfg.min_nonzero} non-zero totals, and for the first {w - 1} month(s) of "
                f"the series. Fitted parameters: {code}-PARAMS files. Time = month the window ends "
                f"in (month start); time_bnds = the whole window, forward. For an area, accumulate "
                f"and fit the area-mean totals; the area mean of index maps is not an index.")
        # parameter files (CF climatology, one per parameter)
        starts = pd.DatetimeIndex([f"{y0}-{m:02d}-01" for m in range(1, 13)])
        cb_start = starts - pd.DateOffset(months=w - 1)
        cb_end = pd.DatetimeIndex([f"{y1}-{m:02d}-01" for m in range(1, 13)]) + pd.offsets.MonthBegin(1)
        for what, arr in params.items():
            pname = f"{product.lower()}_{code.lower()}_{w:02d}m_{what.lower()}"
            meaning = {"SHAPE": ("gamma shape parameter", "1"),
                       "SCALE": ("gamma scale parameter", units),
                       "PZERO": ("probability of a zero total", "1")}[what]
            da = xr.DataArray(arr.astype("float32"), dims=("time", "latitude", "longitude"),
                              coords={"time": starts, "latitude": x.latitude, "longitude": x.longitude},
                              name=pname, attrs={"long_name": f"{meaning[0]} of the {w}-month totals "
                                                 f"for {code}-{w}, {y0}-{y1}", "units": meaning[1],
                                                 "description": desc})
            out = xr.Dataset({pname: da})
            out["climatology_bnds"] = (("time", "nv"), np.stack([cb_start.values, cb_end.values], 1))
            out["time"].attrs = {"long_name": "time (calendar month the window ends in; year = first "
                                              "reference year)", "climatology": "climatology_bnds"}
            geo_attrs(out)
            out.attrs = {"title": f"ERA5 {code}-{w} {meaning[0]}, {cfg.extent_alias}",
                         "reference_period": f"{y0}-{y1}", "product": product,
                         "grid": gattrs.get("grid", ""), "Conventions": "CF-1.8",
                         "created_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
                         "history": f"era5_spi.py from {len(srcs)} monthly files"}
            write_verified(out, pname, param_path(cfg, product, stat, w, what), "climatology_bnds", None)
            written += 1
        # index files, one per year
        vname = f"{product.lower()}_{code.lower()}_{w:02d}m"
        for y in years:
            sel = year == y
            st = times[sel]
            bnd = np.stack([(st - pd.DateOffset(months=w - 1)).values,
                            (st + pd.offsets.MonthBegin(1)).values], 1)
            da = xr.DataArray(idx[sel].astype("float32"), dims=("time", "latitude", "longitude"),
                              coords={"time": st, "latitude": x.latitude, "longitude": x.longitude},
                              name=vname, attrs={"long_name": f"{full}, {w}-month accumulation "
                                                 f"({code}-{w}, reference {y0}-{y1})", "units": "1",
                                                 "description": desc})
            out = xr.Dataset({vname: da})
            out["time_bnds"] = (("time", "nv"), bnd)
            out["time"].attrs = {"long_name": "time (month start of the month the accumulation window "
                                              "ends in)", "bounds": "time_bnds"}
            geo_attrs(out)
            out.attrs = {"title": f"ERA5 {code}-{w}, {cfg.extent_alias}, {y}",
                         "source": f"{monthly_path(cfg, product, stat, y).name} and the {w - 1} "
                                   f"month(s) before it" if w > 1 else monthly_path(cfg, product, stat, y).name,
                         "statistic": f"MONTHLY-{stat}-{code}-{w:02d}M", "reference_period": f"{y0}-{y1}",
                         "time_convention": "time = month start of the month the window ends in; "
                                            "time_bnds = window [first month start, end of last month)",
                         "product": product, "year": int(y), "grid": gattrs.get("grid", ""),
                         "Conventions": "CF-1.8",
                         "created_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
                         "history": "era5_spi.py"}
            write_verified(out, vname, index_path(cfg, product, stat, w, y), "time_bnds", 2)
            written += 1
        log.info("  %s-%d: %d files in %.1f s (fit masked in %.1f %% of cell-months)", code, w,
                 len(years) + 3, time.perf_counter() - t, 100 * np.isnan(params["SHAPE"]).mean())
    return written


def main() -> int:
    ap = argparse.ArgumentParser(description="SPI / SRI from ERA5 monthly totals.")
    ap.add_argument("--config", type=Path, default=DEFAULT_CONFIG, help="settings JSON")
    ap.add_argument("--only", help="comma-separated products, e.g. PPT")
    ap.add_argument("--dry-run", action="store_true", help="plan only")
    args = ap.parse_args()
    try:
        cfg = load_config(args.config)
    except ValueError as exc:
        logging.basicConfig()
        log.error("%s", exc)
        return 2
    log_path = setup_logging(cfg.archive_root / "logs")
    log.info("settings %s; reference %d-%d; windows %s; log %s", cfg.path.name, *cfg.reference,
             cfg.windows, log_path)
    only = {p.strip().upper() for p in args.only.split(",")} if args.only else None
    failed = written = 0
    t0 = time.perf_counter()
    try:
        for product, stat in cfg.products.items():
            if only and product not in only:
                continue
            try:
                written += run_product(cfg, product, stat, args.dry_run)
            except Exception:
                failed += 1
                log.exception("%s %s failed", product, stat)
    except KeyboardInterrupt:
        log.error("interrupted")
        return 130
    log.info("done in %.0f s: %d file(s) written, %d failure(s)", time.perf_counter() - t0, written, failed)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
