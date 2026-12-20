import numpy as np
import pytest
import rasterio
from rasterio.transform import from_origin

from pansharpen import brovey, pansharpen, simple_mean, stretch_to_8bit
from pansharpen.cli import main

CRS = "EPSG:32642"


def write(path, data, res, nodata=0):
    data = data if data.ndim == 3 else data[None]
    with rasterio.open(path, "w", driver="GTiff", count=data.shape[0], height=data.shape[1],
                       width=data.shape[2], dtype=data.dtype, crs=CRS,
                       transform=from_origin(500000, 5700000, res, res), nodata=nodata) as dst:
        dst.write(data)


@pytest.fixture
def pair(tmp_path):
    rng = np.random.default_rng(0)
    pan = (rng.random((200, 200)) * 1000 + 500).astype("uint16")       # 1 m PAN
    ms = (rng.random((3, 50, 50)) * 1000 + 500).astype("uint16")       # 4 m MS
    ms[:, :5, :5] = 0                                                  # nodata corner
    write(tmp_path / "pan.tif", pan, 1)
    write(tmp_path / "ms.tif", ms, 4)
    return tmp_path / "ms.tif", tmp_path / "pan.tif"


def test_brovey_preserves_pan_intensity():
    ms = np.array([[[2.0]], [[4.0]], [[6.0]]])
    pan = np.array([[8.0]])
    out = brovey(ms, pan)
    assert out.mean() == pytest.approx(8.0)                  # intensity equals PAN
    assert out[1, 0, 0] / out[0, 0, 0] == pytest.approx(2)   # band ratios kept


def test_brovey_weights_checked():
    with pytest.raises(ValueError):
        brovey(np.ones((3, 1, 1)), np.ones((1, 1)), weights=[1, 1])


def test_mean():
    assert simple_mean(np.full((2, 1, 1), 2.0), np.full((1, 1), 4.0)).tolist() == [[[3.0]], [[3.0]]]


@pytest.mark.parametrize("method", ["brovey", "mean"])
def test_output_on_pan_grid(pair, tmp_path, method):
    ms, pan = pair
    out = pansharpen(ms, pan, tmp_path / f"{method}.tif", method=method, block=64)
    with rasterio.open(out) as d, rasterio.open(pan) as p:
        assert (d.width, d.height, d.count) == (p.width, p.height, 3)
        assert d.transform == p.transform and d.dtypes[0] == "uint16"
        data = d.read()
        assert np.all(data[:, :20, :20] == 0)   # nodata corner propagated (5 MS px = 20 PAN px)
        assert data[:, 100:, 100:].min() > 0


def test_band_selection_and_8bit(pair, tmp_path):
    ms, pan = pair
    out = pansharpen(ms, pan, tmp_path / "rgb.tif", bands=[3, 2, 1])
    eight = stretch_to_8bit(out, tmp_path / "rgb8.tif")
    with rasterio.open(eight) as d:
        a = d.read()
        assert d.dtypes[0] == "uint8" and a[:, 100:, 100:].min() >= 1 and a.max() == 255


def test_unknown_method(pair, tmp_path):
    with pytest.raises(ValueError, match="unknown method"):
        pansharpen(*pair, tmp_path / "x.tif", method="magic")


def test_cli(pair, tmp_path):
    ms, pan = pair
    assert main([str(ms), str(pan), "-o", str(tmp_path / "c.tif"), "--jpeg"]) == 0
    assert (tmp_path / "c.jpg").exists()
