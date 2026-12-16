"""tests pyNastran.gui.test.pixel_utils (the pixel-count checks; no rendering)"""
import unittest

from pyNastran.gui.test.pixel_utils import (
    pixel_allclose, pixel_absent, MIN_ATOL, MIN_RTOL, MIN_PIXELS)


class TestPixelUtils(unittest.TestCase):
    def test_pixel_allclose(self) -> None:
        """
        pixel_allclose methods, minimum tolerances, and the noise floor
        (exact integer pixel counts):
         - rel (default): 1000 vs 1200 passes (rtol=0.2), 1201 fails
         - abs: 100 vs 105 passes (atol=5), 106 fails
         - both: each check on its own; 1000 vs 1010 fails abs (atol=5)
           while rel passes; atol=20 passes both
         - blended: atol + rtol*expected = 5 + 200 -> 1205 passes, 1206 fails
         - tolerances/min_pixels below the minimums and a bad method raise
           ValueError; expected below the noise floor raises ValueError
           (test design); actual below it fails (nothing drawn)
        """
        pixel_allclose(1200, 1000)
        with self.assertRaises(AssertionError):
            pixel_allclose(1201, 1000)
        pixel_allclose(800, 1000)

        pixel_allclose(105, 100, method='abs')
        with self.assertRaises(AssertionError):
            pixel_allclose(106, 100, method='abs')

        with self.assertRaises(AssertionError):
            pixel_allclose(1010, 1000, method='both')
        pixel_allclose(1010, 1000, method='rel')
        pixel_allclose(1010, 1000, atol=20, method='both')
        with self.assertRaises(AssertionError):
            pixel_allclose(1300, 1000, atol=1000, method='both')

        pixel_allclose(1205, 1000, method='blended')
        with self.assertRaises(AssertionError):
            pixel_allclose(1206, 1000, method='blended')

        for kwargs in ({'rtol': MIN_RTOL / 2}, {'atol': MIN_ATOL - 1, 'method': 'abs'},
                       {'atol': MIN_ATOL - 1, 'method': 'both'},
                       {'rtol': MIN_RTOL / 2, 'method': 'blended'},
                       {'min_pixels': MIN_PIXELS - 1}, {'method': 'isclose'}):
            with self.assertRaises(ValueError, msg=str(kwargs)):
                pixel_allclose(1000, 1000, **kwargs)
        # atol isn't used by 'rel' (and rtol by 'abs'), so they aren't checked
        pixel_allclose(1000, 1000, atol=0)
        pixel_allclose(1000, 1000, rtol=0., method='abs')

        with self.assertRaises(ValueError):
            pixel_allclose(MIN_PIXELS, MIN_PIXELS - 1)
        with self.assertRaises(AssertionError):
            pixel_allclose(MIN_PIXELS - 1, MIN_PIXELS, method='abs')
        pixel_allclose(MIN_PIXELS, MIN_PIXELS)

    def test_pixel_absent(self) -> None:
        """
        pixel_absent: at most atol stray pixels (exact); atol below
        MIN_ATOL or at/above the noise floor raises ValueError
        """
        pixel_absent(0)
        pixel_absent(MIN_ATOL)
        with self.assertRaises(AssertionError):
            pixel_absent(MIN_ATOL + 1)
        pixel_absent(10, atol=10)
        for atol in (MIN_ATOL - 1, MIN_PIXELS):
            with self.assertRaises(ValueError, msg=str(atol)):
                pixel_absent(0, atol=atol)


if __name__ == '__main__':  # pragma: no cover
    unittest.main()
