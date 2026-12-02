# get-era5

Builds a **local archive of daily ERA5 fields** with Google Earth Engine (GEE). Hourly
ERA5 (`ECMWF/ERA5/HOURLY`, 0.25°) is aggregated to UTC days **on Earth Engine's servers**;
only the small daily result is downloaded and written as NetCDF. There is no CDS queue.

Status: **prototype, not yet tested against live Earth Engine.**

## How it works

`era5_gee_daily.py` handles one product (e.g. `PPT`) and one year at a time:

1. builds one Earth Engine image per UTC day, with one band per requested statistic;
2. checks that every day has exactly 24 hourly images;
3. downloads the result with `xee` on the native ERA5 grid (the bbox is widened outwards
   to whole 0.25° cells) and checks that the grid is the one requested;
4. per statistic: plausibility checks, a spot check of one cell against a direct Earth
   Engine query, then writes `*.part`, reads it back, verifies it and renames it into place.

A file is kept only when it holds a complete year, so the current year is rebuilt on each
run until it is complete. If one product-year fails, the run logs it and continues; re-run
to retry.

**Day definition.** Accumulated fields use the 24 hourly amounts stamped 01:00…00:00 (each
covers the hour before its stamp). Wind speed and direction are computed hourly from u and
v before the daily statistic.

Flow variables (`PPT`, `AET`, `PET`, `Q`): `sum` is an amount per day (mm), `max` an
intensity (mm h-1). `PPT` `t` counts the hours of the day with at least 1 mm of rain, 0..24;
the 1 mm threshold is a fixed method choice (it also keeps ERA5's widespread light drizzle
out of the count).

**Wind direction (`WDA`).** Degrees clockwise from north (0 = from the north, 90 = from the
east), the direction the wind blows *from*, in 0…360. ERA5 has no 10 m direction band over
land, so each of the 24 hours gives a unit vector from its u and v; the daily value is the
angle of their mean. Every hour counts the same whatever its speed, and calm hours are left
out. Plain averaging of angles would be wrong (350° and 10° would give 180°).

## Products and statistics

| Product | ERA5 band | Statistics and units |
|---|---|---|
| `PPT` | `total_precipitation`; `max` from `maximum_total_precipitation_rate_since_previous_post_processing` | `sum` mm; `max` mm h-1 = peak rate of the day (largest model time-step rate, not the wettest hour); `t` h = duration: hours with at least 1 mm (0 on dry days) |
| `AET` | `evaporation` (sign flipped, positive = evaporation) | `sum` mm; `max` mm h-1 (largest hourly amount) |
| `PET` | `potential_evaporation` (sign flipped) | `sum` mm; `max` mm h-1 (largest hourly amount) |
| `Q` | `runoff` (surface + sub-surface water leaving the cell; not routed, not river flow) | `sum` mm; `max` mm h-1 (largest hourly amount, for flood risk) |
| `WIND` | 10 m u and v | `speed_mean`, `speed_max` m s-1 (file `WDS`); `dir_mean` degree (file `WDA`) |
| `TAS` | `temperature_2m` | `mean`, `min`, `max` °C |
| `SWVL1`…`SWVL4` | volumetric soil water, layers 0-7, 7-28, 28-100, 100-289 cm | `mean`, `min`, `max` m3 m-3 |

## Layout

```
<output_root>/
  {VAR}/
    DAILY/   COPERNICUS_ERA5_{VAR}_{DAILY-STAT}_{EXTENT}_{YEAR}.nc
  logs/      era5_gee_daily_<UTC timestamp>.log   (full debug log of each run)
```

One folder per variable code as it appears in the file names (`PPT`, `TAS`, `WDS`, ...),
so a variable's whole series sits in one place. `MONTHLY/` and `ANNUAL/` may be added next
to `DAILY/` later.

Examples: `PPT/DAILY/COPERNICUS_ERA5_PPT_DAILY-SUM_RS_2020.nc`,
`WDS/DAILY/COPERNICUS_ERA5_WDS_DAILY-MAX_RS_2020.nc`.

## Setup

1. **Python packages** (inside your venv):
   ```bash
   pip install -r requirements.txt
   ```
2. **Earth Engine access.** You need a Google Cloud project registered for Earth Engine
   (<https://code.earthengine.google.com/register>). Check the terms for your kind of use
   (free for non-commercial use) and your project's quota before large runs.
3. **Authenticate once** (opens a browser; the credentials stay in your user folder):
   ```bash
   earthengine authenticate
   ```
4. **Settings.** Copy the template and fill in your project and paths:
   ```bash
   cp era5_gee_daily.example.json era5_gee_daily.local.json
   ```
   `*.local.json` is gitignored, so the project name and local paths are never committed.

## Usage

```bash
python era5_gee_daily.py --dry-run            # grid, last available day, plan
python era5_gee_daily.py                      # build everything in the settings
python era5_gee_daily.py --only PPT,WIND      # some products only
python era5_gee_daily.py --config other.json  # another settings file
```

### Arguments

| Argument | What it does |
|---|---|
| `--config PATH` | Settings JSON. Default: `era5_gee_daily.local.json` next to the script. |
| `--only PRODUCTS` | Comma-separated products from the settings (e.g. `PPT,WIND`). Default: all. |
| `--dry-run` | Connects to Earth Engine and logs the grid, last complete day and plan. Builds nothing. |
| `--verbose` | Also shows debug details on the console (always in the log file). |

Exit codes: `0` ok; `1` some product-years failed (re-run to retry); `2` settings error;
`130` interrupted (Ctrl+C).

### Settings (`era5_gee_daily.local.json`)

| Key | Default | Meaning |
|---|---|---|
| `ee_project` | required | Earth Engine-enabled Cloud project. |
| `years` | required | Explicit list of years. The current year is cut at the last complete UTC day. |
| `bbox` | required | `{"north", "south", "west", "east"}` in degrees, lon -180..180. |
| `extent_alias` | required | Extent name in file names, e.g. `RS`. |
| `output_root` | required | Archive folder. |
| `overwrite` | `false` | `true` rebuilds files that already exist. |
| `compression` | `"int16"` | `int16`: packed 16-bit integers, smallest (about 4× smaller than float32). `rounded`: float32 rounded to `decimals`. `none`: plain float32. All are zlib-compressed. |
| `decimals` | see template | Decimals kept per product (`SWVL` covers all layers). `int16` lowers it when the value range does not fit, and logs a warning. |
| `products` | required | `{"PPT": ["sum", "max"], ...}`, see the table above. |

## Monthly and annual statistics (`era5_monthly.py`)

Local script (no Earth Engine) that reads the daily archive and writes, next to `DAILY/`:

```
<archive_root>/{VAR}/MONTHLY/COPERNICUS_ERA5_{VAR}_MONTHLY-{M}-D{D}_{EXTENT}_{YEAR}.nc
```

`MONTHLY-<M>-D<D>` = monthly statistic `M` of the daily statistic `D`, e.g.
`TAS_MONTHLY-MEAN-DMAX` = monthly mean of the daily maximum 2 m temperature. One file per
product-statistic-year, 12 time steps.

| Product | Monthly statistics |
|---|---|
| `PPT` | `SUM-DSUM` (mm), `MAX-DMAX` (peak rate, mm h-1), `SUM-DT` (hours with >= 1 mm) |
| `TAS` | `MEAN-DMEAN`, `MEAN-DMAX`, `MAX-DMAX`, `MEAN-DMIN`, `MIN-DMIN` (degC) |
| `Q` | `SUM-DSUM` (mm), `MAX-DMAX` (mm h-1) |
| `AET`, `PET` | `SUM-DSUM` (mm) |
| `WDS` | `MEAN-DMEAN`, `MAX-DMAX` (m s-1) |
| `WDA` | `MEAN-DMEAN`: circular (unit-vector) mean of the daily directions, every day weighted the same |
| `SWVL1`..`SWVL4` | `MEAN-DMEAN` (m3 m-3) |

- **Time stamp, forward:** `time` = month start 00:00 UTC; the value covers
  [month start, next month start), stated by a CF `time_bnds` variable. Months are made of
  UTC days (at UTC-3 a month starts at 21:00 local time the evening before).
- **Complete months only:** every day of the month must be in the daily file; a missing
  daily value gives a missing monthly value.
- **Metadata:** CF two-step `cell_methods` (e.g. `time: maximum within days time: mean over
  days`), a plain `long_name`, and a `description` spelling out the chain hourly → daily →
  monthly, with caveats where they apply (TAS extremes from hourly samples, PET definition
  change in November 2021, WDA not speed-weighted).
- **Packing:** same rule as the daily files (`int16` with a per-file offset; coarser steps,
  logged, when monthly totals do not fit).
- A file is rebuilt when it is missing, older than its daily file, or with `overwrite`.
- **Annual scale:** with `"frequencies": ["MONTHLY", "ANNUAL"]` the same statistics are
  computed over each calendar year (from the daily values: exact annual extremes and circular
  means), one file per year in `{VAR}/ANNUAL/`, named `ANNUAL-<M>-D<D>`, stamped at the year
  start with `time_bnds`.

```bash
cp era5_monthly.example.json era5_monthly.local.json   # set archive_root, extent_alias
python era5_monthly.py                                 # everything in the settings
python era5_monthly.py --only TAS --dry-run            # plan for some products
```

Settings: `archive_root` (folder with `{VAR}/DAILY/` of one extent), `extent_alias`,
`years` (list, or omitted = all years found), `overwrite`, `compression`, `decimals`,
`products` (`{"TAS": ["MEAN-DMEAN", ...]}`). Logs go to `<archive_root>/logs/`.
Speed: TAS `MEAN-DMEAN` for SA (81 years) took 33 s.

## Normals and anomalies (`era5_anomaly.py`)

Local script that reads the monthly files and writes, next to `MONTHLY/`:

```
{VAR}/MONTHLY_NORMALS/COPERNICUS_ERA5_{VAR}_MONTHLY-{STAT}-NORMAL-{MEAN|STD}_{EXTENT}_{Y0}U{Y1}.nc
{VAR}/MONTHLY_ANOMALY-{A|R|Z}/COPERNICUS_ERA5_{VAR}_MONTHLY-{STAT}-ANOMALY-{A|R|Z}_{EXTENT}_{YEAR}.nc
```

- **Reference period:** 1991-2020 (WMO standard normal; `reference` in the settings). It
  is in the normals' file names and in every file's metadata.
- **Normals:** per calendar month and cell, mean and sample standard deviation (n-1) of
  the 30 monthly values; 12 time steps with CF `climatology_bnds`.
- **Anomalies** (every year in the archive): `A` = x - mean (units of the variable);
  `R` = 100 (x - mean) / mean (%), missing where |mean| < `min_normal`; `Z` =
  (x - mean) / std, missing where std < `min_std`. `R` is refused for `TAS` (no true zero).
- **Area series:** anomaly maps describe cells. For an area, average the monthly *values*
  first and take the anomaly of that series. The area mean of an `A` map is the same; of
  `R` or `Z` maps it is not (R: cells weighted equally instead of by their normal;
  Z: each cell scaled by its own spread, larger than the spread of the area mean).
- **Annual scale:** with `"frequencies": ["MONTHLY", "ANNUAL"]`, also `{VAR}/ANNUAL_NORMALS/`
  (one map) and `{VAR}/ANNUAL_ANOMALY-{A|R|Z}/`; annual `R` uses 12 x `min_normal`.
- SPI/SRI: `era5_spi.py` (below). Not yet: circular normals of `WDA`.
- Speed: AET `SUM-DSUM`, SA, normals + A/R/Z for 81 years: 19 s, ~200 MB.

```bash
python era5_anomaly.py --config era5_anomaly.local.json --dry-run
python era5_anomaly.py --config era5_anomaly.local.json --only AET
```

## SPI and SRI (`era5_spi.py`)

Standardized Precipitation Index (`PPT`) and Standardized Runoff Index (`Q`) from the
monthly totals (`SUM-DSUM`), windows of 1, 3, 6 and 12 months:

```
{VAR}/MONTHLY_{SPI|SRI}-{NN}M/COPERNICUS_ERA5_{VAR}_MONTHLY-SUM-DSUM-{SPI|SRI}-{NN}M_{EXTENT}_{YEAR}.nc
{VAR}/MONTHLY_{SPI|SRI}-PARAMS/..._{SPI|SRI}-{NN}M-{SHAPE|SCALE|PZERO}_{EXTENT}_{Y0}U{Y1}.nc
```

- **Method** (McKee et al. 1993; WMO 2012), per cell, calendar month and window, reference
  1991-2020: probability of zero `q`; gamma fit of the non-zero totals (maximum likelihood,
  Thom's approximation); `H = q + (1-q) G(x)`, index = inverse normal of `H`, capped at
  +-3.09. Missing with fewer than 10 non-zero reference totals.
- **Time stamp:** the month the window ENDS in (as every SPI product, e.g. CHIRPS);
  `time_bnds` give the whole window, forward: SPI-3 at 2024-05-01 covers
  [2024-03-01, 2024-06-01). The first `N-1` months of the series are missing.
- **Parameters** are stored (CF climatology), so the series can be reproduced or extended.
- **Area series:** accumulate and fit the area-mean totals; the area mean of index maps is
  not an index.
- Checks (SA rain): equal to an independent implementation with exact gamma MLE within
  0.005; over 1991-2020 mean ~0 and std ~1; temporal r with CHIRPS SPI-3 (2001-2020)
  median 0.65 per cell (0.73 at 20-35 S, 0.62 in the tropics). CHIRPS SPI uses 1996-2025.
- Speed: SA rain, 4 windows x 81 years: 62 s, 3.9 GB memory.

## Zenodo records (`zenodo_assemble.py`)

Assembles one record per extent from the archive, configured by a TOML file
(`zenodo_assemble.example.toml`: packing settings, variable names and all description texts):

- **Packages** of at most `max_zip_mb` (60): one zip per variable and folder; a larger folder
  per statistic; a larger statistic in balanced year ranges. `merge_scales = ["ANNUAL"]` puts a
  variable's whole annual set in one `{EXT}_{VAR}_ANNUAL_ALL.zip` when it fits, to stay under
  Zenodo's 100 files per record. Zips are stored (the NetCDFs are already compressed) and keep
  the archive layout `{VAR}/{FOLDER}/`.
- **Checks:** size cap, CRC of every member, SHA-256 of every member equal to its source.
- **Output folder:** the packages, `source_code.zip` (scripts, example settings, README),
  `files_manifest.csv` (every NetCDF with its package and SHA-256), `checksums_sha256.txt`,
  and `description.html` (pasted into the record's description).
- Unchanged packages are not rebuilt; dry run unless `--apply`.

```bash
python zenodo_assemble.py --config zenodo_assemble.local.sa.toml           # plan
python zenodo_assemble.py --config zenodo_assemble.local.sa.toml --apply   # build
```

## Logging

The console shows progress (`[k/N] year product`), download and write times, file sizes
and the packing used, plus warnings from the plausibility checks. The log file in
`<output_root>/logs/` also has debug details: hourly image counts, spot-check values,
min/mean/max and NaN counts per band, and tracebacks of failures. The run ends with a
summary of files written, up to date and failed.

## To verify on live Earth Engine

- `xee` returns exactly the native grid requested (the script stops if it does not).
- The sign of evaporation and potential evaporation (the script warns if the mean of a
  `sum` is negative after the flip). Potential evaporation's definition changed in
  November 2021; check long series across that date.
- Earth Engine quota and run time for multi-year runs.

## Legacy

Earlier CDS pipelines are kept, untracked, in `prompts/legacy/`: `cds_hourly/` (hourly
download with local daily aggregation) and `cds_daily_stats/` (CDS daily statistics, with
the `setup_cdsapi` scripts). They were dropped because the CDS queue is too slow.
