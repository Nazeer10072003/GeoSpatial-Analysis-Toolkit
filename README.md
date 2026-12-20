# GeoSpatial Analysis Toolkit

Create five spectral index layers from aligned Sentinel-2 reflectance bands, export an NDVI map, or compare two classified rasters. The demo runs offline after installation. No API key or satellite download is needed.

## Run the example

Download the repository with **Code → Download ZIP**, extract it and open a terminal in the folder containing `geotool.py`. Use Python 3.11 or newer.

```sh
python -m pip install numpy rasterio matplotlib
python geotool.py
python -m unittest -v
```

On Windows, try `py` in place of `python` if needed. The demo writes synthetic 20 m data to `demo/` and replaces files with the same names on subsequent runs. Keep your own data in another folder.

Open **demo/map.png** to see a winding channel between fields. In QGIS, open **demo/change.tif**. The westernmost 10 columns should be marked 1, giving 1,000 changed pixels or 40 hectares. These are simulated classes, not observations of a real site.

## Use your own imagery

Prepare cloud- and shadow-masked surface reflectance as single-band GeoTIFFs. Apply the provider's scale and offset first. EVI and SAVI require reflectance units, not integer digital numbers. Mark invalid pixels as NoData. Align all bands to the same CRS, transform and dimensions. For Sentinel-2, a practical option is to aggregate the 10 m bands to the B11 20 m grid before processing.

Save the bands as B02.tif, B03.tif, B04.tif, B08.tif and B11.tif inside a folder named `scene`. Run this from Python in the project folder.

```python
import geotool as geo

geo.indices("scene", "results")
geo.plot_ndvi("results/NDVI.tif", "results/vegetation.png")
```

| Layer | Calculation |
| --- | --- |
| NDVI | (NIR − red) / (NIR + red) |
| NDWI (McFeeters) | (green − NIR) / (green + NIR) |
| NDMI | (NIR − SWIR1) / (NIR + SWIR1) |
| SAVI | 1.5 × (NIR − red) / (NIR + red + 0.5) |
| EVI | 2.5 × (NIR − red) / (NIR + 6 × red − 7.5 × blue + 1) |

Zero or near-zero denominators produce NoData. Outputs are float32 GeoTIFFs with NaN as NoData.

## More examples

After running the demo, try these calls in the same Python session.

```python
geo.clip("demo/NDVI.tif", "subset.tif", (500200, 1899000, 501000, 1900000))
geo.project("subset.tif", "wgs84.tif", "EPSG:4326")
geo.slope("demo/dem.tif", "degrees.tif")
geo.change("demo/before.tif", "demo/after.tif", "changes.tif")
```

- **Clip** uses left, bottom, right and top coordinates in the input CRS. Use north-up images.
- **Project** uses nearest-neighbour sampling. Reprojection alone does not guarantee alignment with another raster.
- **Slope** uses finite differences. Use an unrotated projected grid with horizontal and vertical units in metres.
- **Change** compares aligned class codes with the same legend. Values are 1 for changed, 0 for unchanged and NoData for missing observations.

## Scope and contributions

Start with small areas. Most operations load entire bands into memory. The toolkit does not download imagery, perform atmospheric correction or classify raw scenes.

For bug reports, include the function, error message, package versions and a small reproducible example using synthetic or shareable data. Run the tests before proposing a change.

Released under the [MIT License](LICENSE).
