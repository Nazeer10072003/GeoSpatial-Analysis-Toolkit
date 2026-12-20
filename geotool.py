"""Small, single-band GeoTIFF workflows. Run python geotool.py for a demo."""
from pathlib import Path
import numpy as np
import rasterio as rio
from rasterio.transform import from_origin
from rasterio.windows import Window
from rasterio.warp import calculate_default_transform, reproject, Resampling


def read(path):
    with rio.open(path) as src:
        if src.count != 1 or not src.crs:
            raise ValueError("Expected one georeferenced band")
        return src.read(1, masked=True).astype("float64").filled(np.nan), src.profile


def save(path, data, profile):
    profile = dict(profile, driver="GTiff", dtype="float32", count=1,
                   height=data.shape[0], width=data.shape[1], nodata=np.nan)
    with rio.open(path, "w", **profile) as dst:
        dst.write(data.astype("float32"), 1)


def aligned(*paths):
    data, profile = read(paths[0])
    arrays = [data]
    for path in paths[1:]:
        band, other = read(path)
        if any(profile[k] != other[k] for k in ("width", "height", "transform", "crs")):
            raise ValueError("Input grids differ. Align to the same pixel grid first.")
        arrays.append(band)
    return arrays, profile


def ratio(a, b):
    result = np.full_like(a, np.nan, dtype=float)
    return np.divide(a, b, out=result, where=np.isfinite(b) & (np.abs(b) > 1e-10))


def indices(folder, output):
    """Use surface reflectance, already scaled and cloud masked."""
    paths = [Path(folder) / (b + ".tif") for b in ("B02", "B03", "B04", "B08", "B11")]
    (blue, green, red, nir, swir), profile = aligned(*paths)
    Path(output).mkdir(parents=True, exist_ok=True)
    layers = {
        "NDVI": ratio(nir-red, nir+red),
        "NDWI": ratio(green-nir, green+nir),
        "NDMI": ratio(nir-swir, nir+swir),
        "SAVI": ratio(1.5*(nir-red), nir+red+0.5),
        "EVI": ratio(2.5*(nir-red), nir+6*red-7.5*blue+1),
    }
    for name, layer in layers.items():
        save(Path(output) / (name + ".tif"), layer, profile)


def clip(source, output, bounds):
    """Crop to pixels intersecting (left, bottom, right, top) in source CRS."""
    with rio.open(source) as src:
        if src.count != 1 or not src.crs or not src.transform.is_rectilinear:
            raise ValueError("Expected a north-up georeferenced single band")
        w = src.window(*bounds)
        x, y = int(np.floor(w.col_off)), int(np.floor(w.row_off))
        window = Window(x, y, int(np.ceil(w.col_off+w.width))-x,
                        int(np.ceil(w.row_off+w.height))-y)
        window = window.intersection(Window(0, 0, src.width, src.height))
        data = src.read(1, window=window, masked=True).astype(float).filled(np.nan)
        profile = dict(src.profile, transform=src.window_transform(window))
    save(output, data, profile)


def project(source, output, crs):
    data, profile = read(source)
    with rio.open(source) as src:
        transform, width, height = calculate_default_transform(
            src.crs, crs, src.width, src.height, *src.bounds)
    target = np.full((height, width), np.nan)
    reproject(data, target, src_transform=profile["transform"], src_crs=profile["crs"],
              dst_transform=transform, dst_crs=crs, src_nodata=np.nan,
              dst_nodata=np.nan, resampling=Resampling.nearest)
    save(output, target, dict(profile, transform=transform, crs=crs))


def slope(source, output):
    dem, profile = read(source)
    t, crs = profile["transform"], profile["crs"]
    if not crs.is_projected or crs.linear_units_factor[1] != 1 or t.b or t.d:
        raise ValueError("Use an unrotated projected DEM in metres")
    dy, dx = np.gradient(dem, abs(t.e), abs(t.a))
    result = np.degrees(np.arctan(np.hypot(dx, dy)))
    save(output, np.where(np.isfinite(dem), result, np.nan), profile)


def change(before, after, output):
    (a, b), profile = aligned(before, after)
    save(output, np.where(np.isfinite(a) & np.isfinite(b), a != b, np.nan), profile)


def plot_ndvi(source, output):
    from matplotlib.figure import Figure
    with rio.open(source) as src:
        left, bottom, right, top = src.bounds
        fig = Figure(figsize=(8, 5), layout="constrained")
        ax = fig.subplots()
        img = ax.imshow(src.read(1, masked=True), extent=(left, right, bottom, top),
                        cmap="RdYlGn", vmin=-1, vmax=1, interpolation="nearest")
        ax.set(title="Vegetation index", xlabel=str(src.crs))
        fig.colorbar(img, ax=ax, label="NDVI")
        fig.savefig(output, dpi=160)


def demo(folder):
    root = Path(folder)
    root.mkdir(parents=True, exist_ok=True)
    p = dict(crs=rio.crs.CRS.from_epsg(32644), transform=from_origin(500000, 1900000, 20, 20))
    y, x = np.indices((100, 140))
    water = abs(x-65-12*np.sin(y/15)) < 6
    vegetation = (x//20 + y//25) % 3 / 2
    for band, wet, dry in [
        ("B02", .09, .08), ("B03", .12, .13), ("B04", .06, .21-.16*vegetation),
        ("B08", .02, .24+.35*vegetation), ("B11", .01, .3-.15*vegetation)
    ]:
        save(root / (band+".tif"), np.where(water, wet, dry), p)
    indices(root, root)
    plot_ndvi(root/"NDVI.tif", root/"map.png")
    save(root/"dem.tif", 100+x*2+y*3, p)
    slope(root/"dem.tif", root/"slope.tif")
    save(root/"before.tif", water, p)
    save(root/"after.tif", water | (x < 10), p)
    change(root/"before.tif", root/"after.tif", root/"change.tif")
    clip(root/"NDVI.tif", root/"crop.tif", (500200, 1899000, 501000, 1900000))
    project(root/"crop.tif", root/"geographic.tif", "EPSG:4326")


if __name__ == "__main__":
    demo("demo")
    print("Open demo/map.png or load the GeoTIFFs in QGIS.")
