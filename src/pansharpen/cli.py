"""pansharpen MS.tif PAN.tif -o sharp.tif [--method brovey] [--bands 3 2 1] [--jpeg]"""
from __future__ import annotations

import argparse
from pathlib import Path

from .core import METHODS, pansharpen, stretch_to_8bit


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description="Pansharpen a multispectral image with a panchromatic band.")
    p.add_argument("ms", type=Path, help="multispectral GeoTIFF")
    p.add_argument("pan", type=Path, help="panchromatic GeoTIFF")
    p.add_argument("-o", "--out", type=Path, required=True, help="output GeoTIFF")
    p.add_argument("-m", "--method", choices=sorted(METHODS), default="brovey")
    p.add_argument("-b", "--bands", type=int, nargs="+", help="MS bands to use, 1-based (default: all)")
    p.add_argument("-w", "--weights", type=float, nargs="+", help="intensity weights for Brovey")
    p.add_argument("--block", type=int, default=1024, help="processing block size in PAN pixels")
    p.add_argument("--rgb8", action="store_true", help="also write an 8-bit stretched copy (*_8bit.tif)")
    p.add_argument("--jpeg", action="store_true", help="also write a stretched JPEG quicklook")
    a = p.parse_args(argv)

    out = pansharpen(a.ms, a.pan, a.out, method=a.method, bands=a.bands, weights=a.weights, block=a.block)
    print(f"[ok] {out}")
    if a.rgb8:
        print(f"[ok] {stretch_to_8bit(out, out.with_name(out.stem + '_8bit.tif'))}")
    if a.jpeg:
        print(f"[ok] {stretch_to_8bit(out, out.with_suffix('.jpg'), driver='JPEG')}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
