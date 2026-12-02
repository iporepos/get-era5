#!/usr/bin/env python3
"""
Assemble a Zenodo record (one extent) from the local ERA5 archive: size-capped zip
packages, checksums, source code bundle and the HTML description.

    python zenodo_assemble.py --config zenodo_assemble.local.toml            # plan
    python zenodo_assemble.py --config zenodo_assemble.local.toml --apply    # build

Packing rule (every zip <= max_zip_mb, files stored without recompression: the NetCDF
files are already compressed):

1. one zip per variable and folder when it fits:      SA_TAS_MONTHLY_NORMALS.zip
2. else one zip per statistic of that folder:         SA_TAS_MONTHLY_MEAN-DMAX.zip
3. else that statistic split into year ranges:        SA_TAS_MONTHLY_MEAN-DMAX_1945-1983.zip

Inside each zip the archive layout is kept ({VAR}/{FOLDER}/file.nc), so unzipping every
package into one folder rebuilds the archive tree.

Every zip is verified after writing: size cap, CRC of every member, and the SHA-256 of
every member equal to its source file. The output folder then holds:

  *.zip                    the packages
  source_code.zip          the scripts and example settings listed in [code]
  checksums_sha256.txt     SHA-256 of every file to upload
  files_manifest.csv       every NetCDF: package, path, bytes, SHA-256
  description.html         Zenodo description (simple HTML: p, h3, ul, strong)

A package is rebuilt only when its member list or a member's content changed (from
files_manifest.csv), or with --force. Nothing outside the output folder is written.
"""

import argparse
import csv
import datetime as dt
import hashlib
import html
import re
import sys
import tomllib
import zipfile
from collections import defaultdict
from pathlib import Path

import xarray as xr

HERE = Path(__file__).resolve().parent
NAME_RX = re.compile(r"^COPERNICUS_ERA5_(?P<var>[A-Z0-9]+)_(?P<stat>.+)_(?P<ext>[A-Z]+)_"
                     r"(?P<period>\d{4}(?:U\d{4})?)\.nc$")
MB = 1024 * 1024

# folder -> description used in the package list
def folder_text(folder: str) -> str:
    scale, _, rest = folder.partition("_")
    adj = {"MONTHLY": "monthly", "ANNUAL": "annual"}.get(scale, scale.lower())
    if not rest:
        return f"{adj} values"
    if rest == "NORMALS":
        return f"{adj} normals (mean and standard deviation over the reference period)"
    m = re.fullmatch(r"ANOMALY-([ARZ])", rest)
    if m:
        return {"A": f"{adj} absolute anomalies", "R": f"{adj} relative anomalies (%)",
                "Z": f"{adj} standardized anomalies (z-scores)"}[m.group(1)]
    m = re.fullmatch(r"(SPI|SRI)-(\d+)M", rest)
    if m:
        return f"{m.group(1)}, {int(m.group(2))}-month accumulation"
    m = re.fullmatch(r"(SPI|SRI)-PARAMS", rest)
    if m:
        return f"fitted {m.group(1)} parameters (gamma shape, scale, probability of zero)"
    return f"{adj} {rest.lower()}"


def sha256(path: Path, chunk=8 * MB) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while b := f.read(chunk):
            h.update(b)
    return h.hexdigest()


def load_config(path):
    path = Path(path).resolve()
    with open(path, "rb") as f:
        cfg = tomllib.load(f)
    cfg["_dir"] = path.parent
    return cfg


def rel(cfg, p):
    p = Path(p).expanduser()
    return p if p.is_absolute() else (cfg["_dir"] / p).resolve()


# --------------------------------------------------------------------------- #
# Inventory and packing plan
# --------------------------------------------------------------------------- #
def inventory(cfg):
    root = rel(cfg, cfg["archive_root"])
    ext = cfg["extent_alias"].upper()
    folders = cfg["folders"]
    variables = list(cfg["variables"])
    items = []
    for var in variables:
        vdir = root / var
        if not vdir.is_dir():
            print(f"warning: no folder for {var}")
            continue
        for fdir in sorted(p for p in vdir.iterdir() if p.is_dir()):
            if not any(re.fullmatch(pat.replace("*", ".*"), fdir.name) for pat in folders):
                continue
            for f in sorted(fdir.glob("*.nc")):
                m = NAME_RX.match(f.name)
                if not m or m.group("ext") != ext or m.group("var") != var:
                    continue
                busy = list(fdir.glob("*.part"))
                if busy:
                    raise SystemExit(f"{fdir}: files still being written ({busy[0].name}); "
                                     "run again when the producing run has finished")
                items.append({"var": var, "folder": fdir.name, "stat": m.group("stat"),
                              "period": m.group("period"), "path": f,
                              "arc": f"{var}/{fdir.name}/{f.name}", "bytes": f.stat().st_size})
    return root, ext, items


def split_balanced(files, budget):
    """Consecutive parts of about equal size, as few as the budget allows."""
    total = sum(i["bytes"] for i in files)
    k = -(-total // budget)
    while True:
        target, parts, part, size = total / k, [], [], 0
        for it in files:
            if part and (size + it["bytes"] > budget or
                         (size + it["bytes"] / 2 > target and len(parts) < k - 1)):
                parts.append(part)
                part, size = [], 0
            part.append(it)
            size += it["bytes"]
        parts.append(part)
        if all(sum(i["bytes"] for i in p) <= budget for p in parts):
            return parts
        k += 1


def plan_packages(items, ext, cap, merge_scales=()):
    """List of (zip name, [items]) under the size cap (with a small zip overhead margin)."""
    budget = cap - 1 * MB
    out = []
    # whole scale sets of a variable (e.g. ANNUAL values + normals + anomalies) in one zip
    merged = set()
    for scale in merge_scales:
        by_var = defaultdict(list)
        for it in items:
            if it["folder"].split("_")[0] == scale:
                by_var[it["var"]].append(it)
        for var, group in sorted(by_var.items()):
            if sum(i["bytes"] for i in group) <= budget:
                out.append((f"{ext}_{var}_{scale}_ALL.zip", sorted(group, key=lambda i: i["arc"])))
                merged |= {id(i) for i in group}
    by_folder = defaultdict(list)
    for it in items:
        if id(it) not in merged:
            by_folder[(it["var"], it["folder"])].append(it)
    for (var, folder), group in sorted(by_folder.items()):
        base = f"{ext}_{var}_{folder}"
        if sum(i["bytes"] for i in group) <= budget:
            out.append((f"{base}.zip", group))
            continue
        by_stat = defaultdict(list)
        for it in group:
            by_stat[it["stat"]].append(it)
        for stat, sg in sorted(by_stat.items()):
            # MONTHLY-MEAN-DMAX-ANOMALY-Z in folder MONTHLY_ANOMALY-Z -> MEAN-DMAX (drop what the
            # folder already says); NORMAL-MEAN/STD and SPI parameter names are kept
            short = stat.replace(f"{folder.split('_')[0]}-", "", 1)
            short = re.sub(r"-ANOMALY-[ARZ]$|-(SPI|SRI)-\d+M$", "", short)
            sname = f"{base}_{short}"
            if sum(i["bytes"] for i in sg) <= budget:
                out.append((f"{sname}.zip", sg))
                continue
            for part in split_balanced(sorted(sg, key=lambda i: i["period"]), budget):
                out.append((f"{sname}_{part[0]['period']}-{part[-1]['period']}.zip", part))
    names = [n for n, _ in out]
    if len(set(names)) != len(names):
        raise SystemExit("package names collide; check the folder/statistic naming")
    return out


# --------------------------------------------------------------------------- #
# Writing
# --------------------------------------------------------------------------- #
def write_zip(dst: Path, members: list, cap: int):
    part = dst.with_name(dst.name + ".part")
    with zipfile.ZipFile(part, "w", compression=zipfile.ZIP_STORED, allowZip64=True) as z:
        for it in members:
            z.write(it["path"], it["arc"])
    size = part.stat().st_size
    if size > cap:
        part.unlink()
        raise RuntimeError(f"{dst.name}: {size / MB:.1f} MB exceeds the cap")
    with zipfile.ZipFile(part) as z:
        bad = z.testzip()
        if bad:
            raise RuntimeError(f"{dst.name}: CRC error in {bad}")
        for it in members:
            h = hashlib.sha256()
            with z.open(it["arc"]) as f:
                while b := f.read(8 * MB):
                    h.update(b)
            if h.hexdigest() != it["sha256"]:
                raise RuntimeError(f"{dst.name}: {it['arc']} differs from its source")
    part.replace(dst)


def read_manifest(path: Path):
    if not path.exists():
        return {}
    rows = defaultdict(list)
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            rows[r["package"]].append((r["path"], r["sha256"]))
    return {k: sorted(v) for k, v in rows.items()}


# --------------------------------------------------------------------------- #
# Description
# --------------------------------------------------------------------------- #
def esc(s):
    return html.escape(str(s), quote=False)


def describe(cfg, items, packages, extent_box, years, code_name):
    rec = cfg["record"]
    ref = cfg.get("reference_period", "1991-2020")
    y0, y1 = years
    variables = cfg["variables"]
    P = []
    P.append(f"<p>{esc(rec['intro'].format(region=rec['region'], first=y0, last=y1, n_years=y1 - y0 + 1, reference=ref))}</p>")
    P.append("<h3><strong>Methods</strong></h3>")
    for para in rec["methods"]:
        P.append(f"<p>{esc(para.format(reference=ref))}</p>")
    P.append("<p>Definitions:</p><ul>")
    for d in rec["definitions"]:
        term, _, text = d.partition(":")
        P.append(f"<li>The <strong>{esc(term.strip())}</strong>{esc(':' if text else '')}{esc(text.format(reference=ref)) if text else ''}</li>"
                 if text else f"<li>{esc(term)}</li>")
    P.append("</ul>")
    P.append("<p>Source code:</p>")
    P.append(f"<p>The archive <strong>{esc(code_name)}</strong> holds the Python scripts of the "
             f"workflow ({', '.join(esc(Path(c).name) for c in cfg['code']['files'] if c.endswith('.py'))}) "
             f"and their example settings.</p>")
    P.append("<h3><strong>Specifications</strong></h3><ul>")
    w, s, e, n = extent_box
    specs = [f"Temporal range: {y0} to {y1} (monthly: {y0}-01 to {y1}-12)",
             f"Normal epoch (reference period): {ref}",
             f"Spatial extent ({esc(rec['region'])}): longitude {w:g} to {e:g}, latitude {s:g} to {n:g}",
             *rec["specifications"]]
    P += [f"<li>{esc(x)}</li>" for x in specs]
    P.append("</ul>")
    for title, paras in rec.get("notes", {}).items():
        P.append(f"<p><strong>{esc(title)}</strong></p>")
        P += [f"<p>{esc(x)}</p>" for x in paras]
    P.append("<p><strong>File name convention</strong></p>")
    P += [f"<p>{esc(x)}</p>" for x in rec["naming"]]
    P.append("<h3><strong>Packages</strong></h3>")
    P.append(f"<p>Each package holds at most {cfg['max_zip_mb']} MB; unzipping all of them into "
             "one folder rebuilds the archive tree {VAR}/{FOLDER}/. Large folders are split by "
             "statistic and, if needed, by years (shown in the package name). "
             "checksums_sha256.txt and files_manifest.csv list every file with its SHA-256.</p>")
    by_var = defaultdict(list)
    for name, members in packages:
        by_var[members[0]["var"]].append((name, members))
    for var, pk in by_var.items():
        vinfo = variables[var]
        P.append(f"<p><strong>Files for {esc(vinfo['name'])} ({esc(var)}, {esc(vinfo['units'])})</strong></p>")
        for scale, label in (("ANNUAL", "Annual scale"), ("MONTHLY", "Monthly scale")):
            sel = [(n, m) for n, m in pk if m[0]["folder"].startswith(scale)]
            if not sel:
                continue
            P.append(f"<p><strong>{label}</strong></p><ul>")
            for n, m in sel:
                stats = sorted({i["stat"] for i in m})
                per = sorted(i["period"] for i in m)
                span = per[0] if per[0] == per[-1] else f"{per[0]}-{per[-1]}"
                folders = sorted({i["folder"] for i in m}, key=lambda f: (f.count("_"), f))
                what = "; ".join(folder_text(f) for f in folders)
                st = f"; statistics {', '.join(stats)}" if len(stats) <= 3 else f"; {len(stats)} statistics"
                P.append(f"<li><strong>{esc(n)}</strong> -- {esc(what)}, {esc(span)}{esc(st)} "
                         f"({len(m)} files)</li>")
            P.append("</ul>")
    P.append("<h3><strong>Versions</strong></h3>")
    for v, txt in rec["versions"].items():
        P.append(f"<p><strong>{esc(v)}</strong></p><p>{esc(txt)}</p>")
    P.append("<p><strong>Version naming convention</strong></p>"
             "<p>v{Method Change}.{Major Change}.{Minor Change}</p>")
    P.append("<h3><strong>Sources</strong></h3>")
    P += [f"<p>{esc(x)}</p>" for x in rec["sources"]]
    if rec.get("attribution"):
        P.append(f"<p>{esc(rec['attribution'])}</p>")
    return "\n".join(P) + "\n"


def extent_of(path: Path):
    with xr.open_dataset(path) as ds:
        lat, lon = ds.latitude.values, ds.longitude.values
    h = abs(float(lon[1] - lon[0])) / 2
    return (float(lon.min()) - h, float(lat.min()) - h, float(lon.max()) + h, float(lat.max()) + h)


# --------------------------------------------------------------------------- #
# Main
# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser(description="Assemble a Zenodo record from the ERA5 archive.")
    ap.add_argument("--config", required=True, help="TOML settings")
    ap.add_argument("--apply", action="store_true", help="build (default: plan only)")
    ap.add_argument("--force", action="store_true", help="rebuild every package")
    args = ap.parse_args()
    cfg = load_config(args.config)
    cap = int(cfg.get("max_zip_mb", 60)) * MB
    out_dir = rel(cfg, cfg["output_dir"])
    root, ext, items = inventory(cfg)
    if not items:
        raise SystemExit("no files found; check archive_root, extent_alias, variables and folders")
    packages = plan_packages(items, ext, cap, [s.upper() for s in cfg.get("merge_scales", [])])
    code_name = cfg["code"].get("package", "source_code.zip")
    n_upload = len(packages) + 3                 # + source code, files_manifest, checksums
    total = sum(i["bytes"] for i in items)
    years = (min(int(i["period"][:4]) for i in items if "U" not in i["period"]),
             max(int(i["period"][:4]) for i in items if "U" not in i["period"]))
    print(f"{ext}: {len(items)} NetCDF files, {total / MB / 1024:.2f} GB, years {years[0]}-{years[1]}")
    print(f"packages: {len(packages)} (largest {max(sum(i['bytes'] for i in m) for _, m in packages) / MB:.1f} MB); "
          f"files to upload: {n_upload}")
    limit = int(cfg.get("max_files", 100))
    if n_upload > limit:
        print(f"WARNING: {n_upload} files exceed the per-record limit {limit}; "
              "raise max_zip_mb or split the record")
    by_kind = defaultdict(int)
    for n, m in packages:
        by_kind[m[0]["folder"]] += 1
    print("  per folder: " + ", ".join(f"{k} {v}" for k, v in sorted(by_kind.items())))
    for n, m in packages[:4]:
        print(f"  e.g. {n}: {len(m)} files, {sum(i['bytes'] for i in m) / MB:.1f} MB")
    if not args.apply:
        print("plan only (add --apply to build)")
        return 0

    out_dir.mkdir(parents=True, exist_ok=True)
    print("hashing sources ...", flush=True)
    for it in items:
        it["sha256"] = sha256(it["path"])
    old = read_manifest(out_dir / "files_manifest.csv")
    built = kept = 0
    for k, (name, members) in enumerate(packages, 1):
        dst = out_dir / name
        want = sorted((i["arc"], i["sha256"]) for i in members)
        if not args.force and dst.exists() and old.get(name) == want:
            kept += 1
            continue
        write_zip(dst, members, cap)
        built += 1
        if built % 20 == 0:
            print(f"  {k}/{len(packages)}", flush=True)
    # stale packages from an earlier plan
    current = {n for n, _ in packages} | {code_name}
    stale = [p.name for p in out_dir.glob("*.zip") if p.name not in current]
    for s in stale:
        print(f"  note: {s} is not part of this plan (left in place; remove it before uploading)")
    # source code bundle
    code_dst = out_dir / code_name
    with zipfile.ZipFile(code_dst, "w", compression=zipfile.ZIP_DEFLATED) as z:
        for c in cfg["code"]["files"]:
            p = rel(cfg, c)
            z.write(p, p.name)
    # manifest and checksums
    with open(out_dir / "files_manifest.csv", "w", newline="", encoding="utf-8") as f:
        wri = csv.writer(f)
        wri.writerow(["package", "path", "bytes", "sha256"])
        for name, members in packages:
            for it in members:
                wri.writerow([name, it["arc"], it["bytes"], it["sha256"]])
    box = extent_of(items[0]["path"])
    (out_dir / "description.html").write_text(describe(cfg, items, packages, box, years, code_name),
                                              encoding="utf-8")
    uploads = [n for n, _ in packages] + [code_name, "files_manifest.csv"]
    with open(out_dir / "checksums_sha256.txt", "w", encoding="utf-8") as f:
        for n in uploads:
            f.write(f"{sha256(out_dir / n)}  {n}\n")
    print(f"built {built}, unchanged {kept}; output {out_dir}")
    print(f"upload: {len(packages)} packages + {code_name}, files_manifest.csv, checksums_sha256.txt "
          f"(description.html is pasted into the record's description)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
