# pansharpen-cli

Pansharpening for satellite imagery: fuse a low-resolution **multispectral** image with
a high-resolution **panchromatic** band and get a sharp colour image, from the command
line or from Python.

![Before and after pansharpening](docs/pansharpen_demo.png)

*Quality check with the Wald protocol on Sentinel-2 true colour over Astana (12 July 2024):
the 10 m image was degraded to 20 m as the multispectral input, the mean of its bands at 10 m
served as the panchromatic band, and the result was compared with the original 10 m image.*

| Method | RMSE (0–255) | ERGAS |
|---|---|---|
| Bilinear upsampling, no PAN | 15.9 | 7.7 |
| `mean` | 11.9 | 5.8 |
| `brovey` | **4.4** | **2.2** |

*The simulated PAN matches the colour bands exactly, so this is a best case; with a real PAN
band (Landsat B8 misses blue) expect more colour shift, see the weights tip below.
Contains modified Copernicus Sentinel data 2024.*

## Features
- **Brovey** (with optional per-band weights), **GSA** (adaptive Gram-Schmidt) and **simple mean** methods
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
| `gsa` | `MS_i + g_i (PAN - I)`, `I` fitted to PAN by least squares | keeps colour best when PAN does not cover all bands; weights are found automatically |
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
