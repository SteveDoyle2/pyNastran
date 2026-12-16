"""
Pixel-count checks for the offscreen (headless) GUI tests.

Pixel counts depend on the renderer (a GPU driver locally, Mesa llvmpipe on
CI): shading, multisampling, and edge blending move pixels across the color
thresholds, so a count is a measurement, not an exact result. Every
pixel-count check follows three rules:

 1. render at ``PIXEL_TEST_SIZE`` (so counts and tolerances mean the same
    thing in every test),
 2. with ``lighting='flat'`` and ``quality='draft'`` (no shading, no
    multisampling) -- rules 1 and 2 are ``save_views(..., **PIXEL_VIEW_KWARGS)``,
 3. compare with ``pixel_allclose`` / ``pixel_absent``, whose tolerances
    can't be set below ``MIN_ATOL`` / ``MIN_RTOL`` and whose counts must be
    above the noise floor (``MIN_PIXELS``).

Tests whose subject is the shading, multisampling, or image size itself
(e.g., the lighting and render-quality tests) are the exceptions.
"""
import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkIOImage import vtkPNGReader

PIXEL_TEST_SIZE = (400, 300)
PIXEL_VIEW_KWARGS = {
    'width': PIXEL_TEST_SIZE[0], 'height': PIXEL_TEST_SIZE[1],
    'lighting': 'flat', 'quality': 'draft',
}
#: the smallest count that is above the renderer noise
MIN_PIXELS = 50
#: the smallest allowed tolerances (also the defaults)
MIN_ATOL = 5
MIN_RTOL = 0.2
PIXEL_METHODS = ('abs', 'rel', 'both', 'blended')


def png_rgb(png_filename: str) -> np.ndarray:
    """gets the (npixels, 3) int32 colors of a png (any size)"""
    reader = vtkPNGReader()
    reader.SetFileName(png_filename)
    reader.Update()
    rgb = vtk_to_numpy(reader.GetOutput().GetPointData().GetScalars())
    return rgb[:, :3].astype('int32')


def png_size(png_filename: str) -> tuple[int, int]:
    """gets the (width, height) of a png"""
    reader = vtkPNGReader()
    reader.SetFileName(png_filename)
    reader.Update()
    width, height, unused_depth = reader.GetOutput().GetDimensions()
    return width, height


def read_pixel_png(png_filename: str) -> np.ndarray:
    """
    Gets the (height, width, 3) int32 colors of a png for pixel counting.

    Raises
    ------
    AssertionError
        the png isn't ``PIXEL_TEST_SIZE`` (see ``PIXEL_VIEW_KWARGS``)
    """
    width, height = png_size(png_filename)
    assert (width, height) == PIXEL_TEST_SIZE, (
        f'{png_filename}: pixel counts need a {PIXEL_TEST_SIZE} image, not '
        f'{(width, height)}; use save_views(..., **PIXEL_VIEW_KWARGS)')
    # vtk images start at the bottom row; the counts don't care
    return png_rgb(png_filename).reshape(height, width, 3)


def pixel_allclose(actual: int, expected: int,
                   atol: float=MIN_ATOL, rtol: float=MIN_RTOL,
                   method: str='rel', min_pixels: int=MIN_PIXELS,
                   label: str='') -> None:
    """
    Checks that a pixel count matches the expected count.

    Parameters
    ----------
    actual : int
        the count from this render
    expected : int
        the reference count: the measured local value (written in the
        test) or a count from another render in the same test
    atol : float; default=MIN_ATOL
        absolute tolerance in pixels (>= MIN_ATOL)
    rtol : float; default=MIN_RTOL
        relative tolerance, as a fraction of ``expected`` (>= MIN_RTOL)
    method : str; default='rel'
        'abs' : |actual - expected| <= atol
        'rel' : |actual - expected| <= rtol * expected
        'both' : the abs and the rel checks each pass on their own
        'blended' : |actual - expected| <= atol + rtol * expected
            (what np.allclose does)
    min_pixels : int; default=MIN_PIXELS
        the noise floor (>= MIN_PIXELS); both counts must reach it
    label : str; default=''
        names the check in the error message

    Raises
    ------
    ValueError
        a bad method, a tolerance/noise floor below its minimum, or
        ``expected`` below the noise floor (the test is measuring noise:
        draw a bigger feature instead of loosening the check)
    AssertionError
        ``actual`` is below the noise floor (nothing was drawn) or doesn't
        match ``expected``

    Notes
    -----
    'both' is limited by the tighter tolerance: on a 20,000 pixel count,
    atol=5 allows 0.025%, so pass an atol that fits the feature.
    """
    if method not in PIXEL_METHODS:
        raise ValueError(f'method={method!r} is not in {PIXEL_METHODS}')
    if method in {'abs', 'both', 'blended'} and atol < MIN_ATOL:
        raise ValueError(f'atol={atol} is below the minimum (MIN_ATOL={MIN_ATOL})')
    if method in {'rel', 'both', 'blended'} and rtol < MIN_RTOL:
        raise ValueError(f'rtol={rtol} is below the minimum (MIN_RTOL={MIN_RTOL})')
    if min_pixels < MIN_PIXELS:
        raise ValueError(f'min_pixels={min_pixels} is below the minimum (MIN_PIXELS={MIN_PIXELS})')

    actual = int(actual)
    expected = int(expected)
    name = f'{label}: ' if label else ''
    if expected < min_pixels:
        raise ValueError(
            f'{name}expected={expected} pixels is below the noise floor ({min_pixels}); '
            'draw a bigger feature (or move the camera closer)')
    assert actual >= min_pixels, (
        f'{name}actual={actual} pixels is below the noise floor ({min_pixels}); '
        f'expected={expected}')

    diff = abs(actual - expected)
    abs_tol = atol
    rel_tol = rtol * expected
    if method == 'abs':
        is_close = diff <= abs_tol
    elif method == 'rel':
        is_close = diff <= rel_tol
    elif method == 'both':
        is_close = diff <= abs_tol and diff <= rel_tol
    else:  # blended
        is_close = diff <= abs_tol + rel_tol
    assert is_close, (
        f'{name}actual={actual} expected={expected} diff={diff} '
        f'(method={method!r}, atol={atol}, rtol={rtol} -> {rel_tol:g} pixels)')


def pixel_absent(count: int, atol: float=MIN_ATOL, label: str='') -> None:
    """
    Checks that a feature isn't drawn: at most ``atol`` stray pixels.

    Parameters
    ----------
    count : int
        the pixel count
    atol : float; default=MIN_ATOL
        the allowed stray pixels (MIN_ATOL <= atol < MIN_PIXELS, so absent
        and drawn can't both pass)
    label : str; default=''
        names the check in the error message
    """
    if atol < MIN_ATOL:
        raise ValueError(f'atol={atol} is below the minimum (MIN_ATOL={MIN_ATOL})')
    if atol >= MIN_PIXELS:
        raise ValueError(f'atol={atol} must be below the noise floor (MIN_PIXELS={MIN_PIXELS})')
    count = int(count)
    name = f'{label}: ' if label else ''
    assert count <= atol, f'{name}count={count} pixels; expected none (atol={atol})'
