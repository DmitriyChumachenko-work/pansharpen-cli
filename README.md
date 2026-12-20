# pansharpen-cli

Pansharpening for satellite imagery: fuse a low-resolution **multispectral** image with
a high-resolution **panchromatic** band and get a sharp colour image, from the command
line or from Python.

<!-- TODO: add a before/after crop (MS vs pansharpened) from open Landsat 8/9 data -->

## Features
- **Brovey** (with optional per-band weights) and **simple mean** methods
- Works on scenes of any size: the MS image is resampled onto the PAN grid on the fly
  (`WarpedVRT`) and processed in blocks, so memory use stays flat
- Any sensor and CRS: Landsat 8/9 (30 m MS + 15 m PAN), SPOT, Pléiades, WorldView...
- Keeps the input data type and nodata; writes tiled, compressed GeoTIFF
- Optional 8-bit percentile stretch and JPEG quicklook for reports

## Install
```bash
pip install git+https://github.com/DmitriyChumachenko-work/pansharpen-cli
```

## Usage: Landsat 8/9 natural colour
Landsat Collection 2 Level-1 provides B4/B3/B2 at 30 m and B8 (PAN) at 15 m.
Stack the colour bands first (for example with `gdal_merge.py -separate`), then:
```bash
pansharpen rgb_30m.tif LC09_..._B8.TIF -o sharp_15m.tif --method brovey --jpeg
```

From Python:
```python
from pansharpen import pansharpen, stretch_to_8bit
out = pansharpen("ms.tif", "pan.tif", "sharp.tif", method="brovey", bands=[3, 2, 1])
stretch_to_8bit(out, "sharp.jpg", driver="JPEG")
```

## Methods
| Method | Formula | Notes |
|---|---|---|
| `brovey` | `MS_i * PAN / I`, `I = Σ w_i MS_i` | sharp, strong colour shift if PAN and MS spectra differ |
| `mean` | `(MS_i + PAN) / 2` | soft, colour-safe baseline |

Tip: the Landsat 8/9 PAN band covers about 0.50–0.68 µm (green to red) and misses blue,
so giving blue a lower weight in the intensity (`-w 0.2 0.4 0.4` for B2 B3 B4 order)
usually reduces colour distortion.

## Tests
```bash
pip install -e .[test]
pytest
```

## License
MIT
