"""Pansharpening of multispectral imagery with a panchromatic band."""
from .core import METHODS, brovey, simple_mean, pansharpen, stretch_to_8bit

__all__ = ["METHODS", "brovey", "simple_mean", "pansharpen", "stretch_to_8bit"]
__version__ = "0.1.0"
