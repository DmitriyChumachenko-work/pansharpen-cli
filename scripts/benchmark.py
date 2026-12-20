"""Time pansharpening of a full scene and check spectral consistency.

Usage:
    python scripts/benchmark.py PAN.tif MS_BAND1.tif [MS_BAND2.tif ...] --workdir out/

The MS bands are stacked into one GeoTIFF first (timed separately), then every
method is run on the whole scene. Spectral consistency: the result is averaged back
to the MS grid and compared with the input MS (ERGAS-like, lower is better).
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np
import rasterio
from rasterio.enums import Resampling

from pansharpen import pansharpen
from pansharpen.core import METHODS


def stack(paths, out):
    with rasterio.open(paths[0]) as s:
        prof = s.profile.copy()
    prof.update(count=len(paths), driver="GTiff", tiled=True, blockxsize=512, blockysize=512,
                compress="deflate", BIGTIFF="IF_SAFER")
    with rasterio.open(out, "w", **prof) as d:
        for i, p in enumerate(paths, 1):
            with rasterio.open(p) as s:
                d.write(s.read(1), i)
    return out


def consistency(ms_path, out_path):
    with rasterio.open(ms_path) as m, rasterio.open(out_path) as o:
        ms = m.read().astype(float)
        back = o.read(out_shape=(o.count, m.height, m.width), resampling=Resampling.average).astype(float)
    ok = np.all(ms > 0, 0) & np.all(back > 0, 0)
    rel = [np.sqrt(np.mean((back[i][ok] - ms[i][ok]) ** 2)) / ms[i][ok].mean() for i in range(ms.shape[0])]
    return round(100 * float(np.sqrt(np.mean(np.square(rel)))), 2)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("pan", type=Path)
    p.add_argument("ms", type=Path, nargs="+")
    p.add_argument("--workdir", type=Path, default=Path("bench_out"))
    a = p.parse_args()
    a.workdir.mkdir(parents=True, exist_ok=True)
    res = {}
    t = time.perf_counter()
    ms = stack(a.ms, a.workdir / "ms_stack.tif")
    res["stack_seconds"] = round(time.perf_counter() - t, 1)
    with rasterio.open(a.pan) as s:
        res["pan_pixels"] = [s.width, s.height]
    for m in sorted(METHODS):
        out = a.workdir / f"sharp_{m}.tif"
        t = time.perf_counter()
        pansharpen(ms, a.pan, out, method=m)
        res[m] = {"seconds": round(time.perf_counter() - t, 1), "consistency": consistency(ms, out)}
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
