"""Optional re-extraction via Astropy FITS_rec and direct sort, after prepare.py.
Run python inputs.py DATA_DIRECTORY WORK_DIRECTORY. dainuofei, CC BY 4.0.
"""

import csv
import gzip
import shutil
import sys
import tempfile
from decimal import Decimal
from pathlib import Path

import numpy as np
from astropy.io import fits


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def one(table, tag, rows):
    def pair(key):
        return np.array([table[key + "1"], table[key + "2"]], dtype=float)

    p = pair("parallax_over_error")
    r = pair("ruwe")
    v = pair("astrometric_params_solved")
    sep = table["sep_AU"].astype(float)
    theta = table["pairdistance"].astype(float) * 3600
    keep = np.cumprod(
        [
            np.isfinite(sep + theta) & (sep > 0) & (theta >= 0.5),
            np.isfinite(p).all(axis=0) & (p.min(axis=0) > 20),
            np.isfinite(r).all(axis=0) & (r.min(axis=0) > 0) & (r.max(axis=0) < 1.4),
            np.isfinite(v).all(axis=0) & (v == 31).all(axis=0),
            p.min(axis=0) > 50,
        ],
        axis=0,
    )
    rank = keep.sum(axis=0)
    idx = np.flatnonzero(rank)
    idx = idx[np.argsort(sep[idx], kind="stable")]
    patch = np.searchsorted(np.arange(1, 12) * 30, table["ra1"][idx], side="right")
    patch += 12 * np.searchsorted(
        np.arange(-2, 3) / 3, np.sin(np.deg2rad(table["dec1"][idx])), side="right"
    )
    target = rows[rows["shift"] == tag]
    for name, values in [("s", sep[idx]), ("level", rank[idx]), ("sky", patch)]:
        check(np.array_equal(target[name], values), "input " + name)
    print("All fields match", tag, len(idx))
    order = idx[rank[idx] >= 3 + tag]
    out = []
    for j, i in enumerate(order):
        if 131484 < sep[i] < 131591:
            ids = sorted([int(table["source_id1"][i]), int(table["source_id2"][i])])
            out.append(
                [
                    str(Decimal.from_float(float(sep[i]))),
                    "S" if tag else "F" if rank[i] >= 4 else "U",
                    *ids,
                    j + 1,
                ]
            )
    return out


def main(data, path):
    rows = np.load(path / "rows.npy", allow_pickle=False)
    selected = []
    for n, name in enumerate(("all_columns_catalog", "all_columns_catalog_shift")):
        with tempfile.TemporaryDirectory(dir=path) as scratch:
            dest = Path(scratch) / "unpacked.fits"
            with gzip.open(data / (name + ".fits.gz")) as f, dest.open("wb") as out:
                shutil.copyfileobj(f, out, 1 << 20)
            with fits.open(dest, memmap=True) as hdus:
                selected.extend(one(hdus[1].data, n, rows))
    with (path / "local.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["sep_AU", "group", "min_source_id", "max_source_id", "rank_Qmain_or_Fshift"])
        w.writerows(sorted(selected, key=lambda r: float(r[0])))


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
