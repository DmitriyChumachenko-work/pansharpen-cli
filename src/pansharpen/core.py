"""Pansharpening algorithms and a windowed driver that keeps memory use flat.

The multispectral (MS) image is resampled on the fly onto the panchromatic (PAN)
grid with a WarpedVRT, so scenes of any size are processed block by block.
"""
from __future__ import annotations

from pathlib import Path
from typing import Callable, Sequence

import numpy as np
import rasterio
from rasterio.enums import Resampling
from rasterio.vrt import WarpedVRT
from rasterio.windows import Window

EPS = 1e-6


def brovey(ms: np.ndarray, pan: np.ndarray, weights: Sequence[float] | None = None) -> np.ndarray:
    """Brovey transform: each band is scaled by PAN / intensity.

    ms: (bands, rows, cols) float array on the PAN grid; pan: (rows, cols).
    weights: per-band weights of the intensity (default: equal).
    """
    w = np.full(ms.shape[0], 1.0 / ms.shape[0]) if weights is None else np.asarray(weights, float)
    if w.shape[0] != ms.shape[0]:
        raise ValueError(f"expected {ms.shape[0]} weights, got {w.shape[0]}")
    if not np.all(np.isfinite(w)) or np.any(w < 0) or not w.sum() > 0:
        raise ValueError(f"weights must be zero or positive with a sum above zero, got {list(w)}")
    intensity = np.tensordot(w / w.sum(), ms, axes=1)
    ratio = pan / np.maximum(intensity, EPS)
    return ms * ratio


def simple_mean(ms: np.ndarray, pan: np.ndarray, weights=None) -> np.ndarray:
    """Average of each MS band with PAN. Robust, keeps colours, softer detail."""
    return 0.5 * (ms + pan)


def gsa(ms: np.ndarray, pan: np.ndarray, stats: tuple[np.ndarray, np.ndarray]) -> np.ndarray:
    """Adaptive Gram-Schmidt: add to each band the PAN detail that the MS bands cannot explain.

    stats: band weights of the intensity with the offset last, and the gain of every band (``gsa_stats``).
    """
    coef, gain = stats
    intensity = np.tensordot(coef[:-1], ms, axes=1) + coef[-1]
    return ms + gain[:, None, None] * (pan - intensity)


def gsa_stats(ms_src, pan_src, bands: Sequence[int], size: int = 1024) -> tuple[np.ndarray, np.ndarray]:
    """Fit PAN = sum(w_i * MS_i) + offset once for the whole scene, on a reduced copy, so blocks have no seams."""
    k = max(1.0, max(ms_src.width, ms_src.height) / size)
    w, h = max(1, round(ms_src.width / k)), max(1, round(ms_src.height / k))
    grid = dict(crs=ms_src.crs, width=w, height=h, resampling=Resampling.average,
                transform=ms_src.transform * rasterio.Affine.scale(ms_src.width / w, ms_src.height / h))
    with WarpedVRT(ms_src, **grid) as m, WarpedVRT(pan_src, add_alpha=pan_src.nodata is None, **grid) as p:
        ms, pan = m.read(list(bands)).astype("float64"), p.read(1).astype("float64")
        ok = np.all(m.read_masks(list(bands)) > 0, axis=0) & (p.dataset_mask() > 0)
    if ok.sum() <= len(bands) + 1:
        raise ValueError("MS and PAN have too few common pixels for the gsa method")
    x = np.vstack([ms[:, ok], np.ones(ok.sum())])
    coef = np.linalg.lstsq(x.T, pan[ok], rcond=None)[0]
    intensity = coef @ x
    var = intensity.var()
    if var <= 0:
        raise ValueError("the image has no contrast; use another method")
    gain = np.array([np.mean((b - b.mean()) * (intensity - intensity.mean())) for b in x[:-1]]) / var
    return coef, gain


METHODS: dict[str, Callable] = {"brovey": brovey, "mean": simple_mean, "gsa": gsa}


def _blocks(height: int, width: int, size: int):
    for row in range(0, height, size):
        for col in range(0, width, size):
            yield Window(col, row, min(size, width - col), min(size, height - row))


def pansharpen(
    ms_path: str | Path,
    pan_path: str | Path,
    out_path: str | Path,
    *,
    method: str = "brovey",
    bands: Sequence[int] | None = None,
    weights: Sequence[float] | None = None,
    block: int = 1024,
    resampling: Resampling = Resampling.bilinear,
) -> Path:
    """Pansharpen ``ms_path`` with ``pan_path`` and write a tiled GeoTIFF."""
    try:
        func = METHODS[method]
    except KeyError:
        raise ValueError(f"unknown method {method!r}; choose from {sorted(METHODS)}") from None

    out_path = Path(out_path)
    with rasterio.open(pan_path) as pan_src, rasterio.open(ms_path) as ms_src:
        if pan_src.crs is None or ms_src.crs is None:
            raise ValueError("both inputs need a CRS")
        bands = list(bands or range(1, ms_src.count + 1))
        dtype = ms_src.dtypes[bands[0] - 1]
        info = np.iinfo(dtype) if np.issubdtype(dtype, np.integer) else None
        nodata = ms_src.nodata if ms_src.nodata is not None else 0

        if method == "gsa":
            weights = gsa_stats(ms_src, pan_src, bands)

        profile = pan_src.profile.copy()
        profile.update(driver="GTiff", count=len(bands), dtype=dtype, nodata=nodata,
                       tiled=True, blockxsize=512, blockysize=512, compress="deflate",
                       BIGTIFF="IF_SAFER")
        vrt_opts = dict(crs=pan_src.crs, transform=pan_src.transform, width=pan_src.width,
                        height=pan_src.height, resampling=resampling)
        with WarpedVRT(ms_src, **vrt_opts) as ms_vrt, rasterio.open(out_path, "w", **profile) as dst:
            for win in _blocks(pan_src.height, pan_src.width, block):
                pan = pan_src.read(1, window=win).astype("float64")
                ms = ms_vrt.read(bands, window=win).astype("float64")
                valid = (pan_src.read_masks(1, window=win) > 0) & np.all(
                    ms_vrt.read_masks(bands, window=win) > 0, axis=0)
                out = func(ms, pan, weights)
                if info is not None:
                    out = np.clip(np.rint(out), info.min, info.max)
                out = out.astype(dtype)
                # A valid pixel may equal the nodata value (a true 0); move it one step so that it is not lost.
                clash = valid & (out == nodata)
                if clash.any():
                    step = nodata - 1 if info is not None and nodata >= info.max else nodata + 1
                    out[clash] = step if info is not None else np.nextafter(np.array(nodata, dtype), np.array(np.inf, dtype))
                out[:, ~valid] = nodata
                dst.write(out, window=win)
    return out_path


def stretch_to_8bit(src_path: str | Path, out_path: str | Path, low: float = 2, high: float = 98,
                    driver: str = "GTiff") -> Path:
    """Percentile stretch to 8-bit, per band (good for quicklooks and JPEG export)."""
    out_path = Path(out_path)
    with rasterio.open(src_path) as src:
        # estimate percentiles on a decimated read so large scenes stay cheap
        f = max(1, max(src.width, src.height) // 2048)
        sample = src.read(out_shape=(src.count, src.height // f or 1, src.width // f or 1),
                          masked=True, resampling=Resampling.nearest)
        lo_hi = [np.percentile(b.compressed(), (low, high)) if b.count() else (0, 1) for b in sample]

        profile = src.profile.copy()
        profile.update(driver=driver, dtype="uint8", nodata=0)
        for k in ("tiled", "blockxsize", "blockysize", "compress", "BIGTIFF"):
            if driver != "GTiff":
                profile.pop(k, None)
        with rasterio.open(out_path, "w", **profile) as dst:
            for win in _blocks(src.height, src.width, 2048):
                data = src.read(window=win, masked=True).astype("float64")
                out = np.zeros(data.shape, dtype="uint8")
                for i, (lo, hi) in enumerate(lo_hi):
                    scaled = (data[i] - lo) / max(hi - lo, EPS) * 254 + 1  # 0 is reserved for nodata
                    out[i] = np.clip(scaled, 1, 255).filled(0)
                dst.write(out, window=win)
    return out_path
