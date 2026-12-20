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

## Speed and quality on full scenes
Measured on 20 December 2026 on a 4-vCPU cloud VM (Intel Xeon 2.1 GHz, 16 GB RAM) with
[`scripts/benchmark.py`](scripts/benchmark.py). Whole scenes, default block size, deflate output.
"Consistency" is the result averaged back to the multispectral grid and compared with the
input (ERGAS-like, lower = fewer colour changes).

| Scene | Input | Output | `mean` | `brovey` | `gsa` |
|---|---|---|---|---|---|
| Landsat 8, path 158 row 24 (north Kazakhstan), 10 Jul 2021 | B4 B3 B2 at 30 m + B8 PAN at 15 m | 16101 × 16281 px, 15 m | 48 s / 1.8 | 51 s / 2.1 | 58 s / **1.0** |
| Sentinel-2 L2A tile 42UXB (Astana), 12 Jul 2024 | B5 B6 B7 B11 B12 at 20 m + B8 at 10 m as PAN | 10980 × 10980 px, 10 m | 103 s / 33.2 | 100 s / 39.7 | 96 s / **3.5** |

So a full Landsat scene is sharpened in about **one minute**. Stacking the bands took 7–8 s more.
For Sentinel-2 red-edge and SWIR bands only `gsa` is usable: B8 (NIR) does not look like SWIR,
so `mean` and `brovey` change the colours a lot.

Data: Landsat 8 Collection 1 from the Google Cloud public dataset (`gcp-public-data-landsat`),
courtesy of the U.S. Geological Survey; Sentinel-2 L2A COGs from the AWS open data registry
(`sentinel-cogs`). Contains modified Copernicus Sentinel data 2024.

To reproduce:
```bash
python scripts/benchmark.py LC08_..._B8.TIF LC08_..._B4.TIF LC08_..._B3.TIF LC08_..._B2.TIF --workdir out/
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
