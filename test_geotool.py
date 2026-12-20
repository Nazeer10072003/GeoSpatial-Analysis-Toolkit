import unittest
from tempfile import TemporaryDirectory
import geotool as g


class TestToolkit(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = TemporaryDirectory()
        cls.root = g.Path(cls.tmp.name)
        g.demo(cls.root)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def layer(self, name):
        return g.read(self.root / (name + ".tif"))[0]

    def test_indices(self):
        for name, value in dict(NDVI=.03/.45, NDWI=-.11/.37, NDMI=-.06/.54,
                                SAVI=.045/.95, EVI=.075/1.9).items():
            self.assertAlmostEqual(self.layer(name)[0, 0], value, places=6)

    def test_missing(self):
        self.assertTrue(g.np.isnan(g.ratio(g.np.array([1.]), g.np.array([0.]))[0]))
        a, p = g.read(self.root/"before.tif")
        a[0, 0] = g.np.nan
        g.save(self.root/"gap.tif", a, p)
        g.change(self.root/"gap.tif", self.root/"after.tif", self.root/"masked.tif")
        self.assertTrue(g.np.isnan(self.layer("masked")[0, 0]))

    def test_slope(self):
        self.assertAlmostEqual(self.layer("slope")[0, 0], 10.2194, places=3)

    def test_change(self):
        self.assertEqual(self.layer("change").sum(), 1000)

    def test_crop(self):
        self.assertEqual(self.layer("crop").shape, (50, 40))
        with self.assertRaises(ValueError):
            g.aligned(self.root/"crop.tif", self.root/"NDVI.tif")

    def test_projection(self):
        self.assertEqual(g.read(self.root/"geographic.tif")[1]["crs"].to_epsg(), 4326)

    def test_map(self):
        self.assertGreater((self.root/"map.png").stat().st_size, 1000)
