"""swot_coastal: SWOT KaRIn HR processing for coastal and estuarine environments.

Reusable building blocks to search and subset SWOT L2 HR products (PIXC, Raster),
filter them on quality flags, apply geophysical and vertical-datum corrections,
attribute a tide level from tide gauges, rebuild intertidal topography and
validate it against LiDAR references, and analyse estuarine water-surface
gradients. Sentinel-2 waterlines complement SWOT for intertidal mapping.
"""

__version__ = "0.2.0"

__all__ = ["__version__"]
