# pylint: disable=C0326
"""
Defines the faces for representing the PBARL/PBEAML cards as 3D objects
instead of just 1D elements.

These functions intentionally do not handle offsets.
Node 1/2 should be the offset/actual coordinates.

The *_setup functions draw each section about an arbitrary origin; the
*_faces functions (and ``move_section_origins``) then put the element axis
where Nastran does:
 - origin='centroid'     : CBAR/PBARL (the axis is the centroid)
 - origin='shear_center' : CBEAM/PBEAML (the axis is the shear center,
                           ``section_shear_center``)

The following shapes are supported:
 - ROD, TUBE, BAR, BOX
 - I, I1, H, L, T, T1, T2, Z, HEXA
 - CHAN, CHAN1, HAT

The following shapes aren't supported:
 - CROSS, TUBE2, CHAN2, BOX1, HAT1, DBOX

"""
import numpy as np
from pyNastran.nptyping_interface import NDArray3float, NDArray33float, NDArrayN3float
from pyNastran.bdf.cards.aero.utils import elements_from_quad, tri_cap
from pyNastran.bdf.cards.properties.bars import section_shear_center

Faces = list[list[int]]
Dim1 = np.ndarray | tuple[float]
Dim2 = np.ndarray | tuple[float, float]
Dim3 = np.ndarray | tuple[float, float, float]
Dim4 = np.ndarray | tuple[float, float, float, float]
Dim6 = np.ndarray | tuple[float, float, float, float, float, float]

# sections whose *_setup outline is already centered on the centroid (and
# whose points are not a single perimeter, so the shoelace formula can't be used)
_CENTERED_SETUPS = {'ROD', 'TUBE', 'BAR', 'BOX'}


def _polygon_centroid(yz: np.ndarray) -> np.ndarray:
    """(y, z) area centroid of a simple polygon (shoelace formula)"""
    y = yz[:, 0]
    z = yz[:, 1]
    y2 = np.roll(y, -1)
    z2 = np.roll(z, -1)
    cross = y * z2 - y2 * z
    area = cross.sum() / 2.
    return np.array([((y + y2) * cross).sum(), ((z + z2) * cross).sum()]) / (6. * area)


def move_section_origins(beam_type: str,
                         points1: NDArrayN3float, points2: NDArrayN3float,
                         dim1: np.ndarray, dim2: np.ndarray,
                         origin: str='centroid') -> tuple[NDArrayN3float, NDArrayN3float]:
    """
    Moves the end A/B section outlines (x, y, z) from a *_setup function so the
    element axis is at the centroid or the shear center.

    Parameters
    ----------
    beam_type : str
        the PBARL/PBEAML TYPE
    points1, points2 : (npoint, 3) float ndarray
        the end A/B outlines from the *_setup function
    dim1, dim2 : list[float]
        the end A/B DIMi values
    origin : str; default='centroid'
        'centroid' : CBAR/PBARL (the CBAR axis is the centroid)
        'shear_center' : CBEAM/PBEAML (the CBEAM axis is the shear center)

    Returns
    -------
    points1, points2 : (npoint, 3) float ndarray
        the moved outlines (copies)

    Notes
    -----
    Each end is moved by its own centroid/shear center, so a tapered PBEAML
    with an offset shear center (e.g., a CHAN) is drawn skewed, like NX's
    N1(A)/N1(B).  The outline must be a single perimeter in order
    (shoelace centroid) unless beam_type is in _CENTERED_SETUPS.
    """
    if origin not in ('centroid', 'shear_center'):
        raise ValueError(f'origin={origin!r} is not in [centroid, shear_center]')
    points_out = []
    for points, dim in ((points1, dim1), (points2, dim2)):
        points = np.array(points, dtype='float64')
        if beam_type not in _CENTERED_SETUPS:
            points[:, 1:] -= _polygon_centroid(points[:, 1:])
        if origin == 'shear_center':
            points[:, 1:] -= section_shear_center(beam_type, dim)
        points_out.append(points)
    return points_out[0], points_out[1]


def _transform_points(n1: NDArray3float,
                      n2: NDArray3float,
                      points1: NDArrayN3float,
                      points2: NDArrayN3float,
                      xform: NDArray33float) -> NDArrayN3float:
    points_list = []
    for nid, points in [(n1, points1), (n2, points2)]:
        pointsi = points @ xform + nid
        points_list.append(pointsi)
    return np.vstack(points_list)

def rod_setup(dim1: Dim1, dim2: Dim1,
              ) -> tuple[Faces, np.ndarray, np.ndarray]: # validated
    """defines points in a circle with triangle based end caps"""
    # 4,8,12,16,... becomes 5,9,13,17,...
    ntheta = 17
    thetas = np.radians(np.linspace(0., 360., ntheta))

    nfaces = 0
    all_faces = []
    points_list = []
    x = np.zeros(ntheta)
    for dim in (dim1, dim2):
        radius, = dim
        y = radius * np.cos(thetas)
        z = radius * np.sin(thetas)
        xyz = np.vstack([x, y, z]).T
        assert xyz.shape == (ntheta, 3), xyz.shape

        # the tri_cap buils triangles that fan out from the first node
        tris = tri_cap(ntheta)

        # we need to use the tolist because we're going to
        # combine quads and tris (the elements have different
        # lengths)
        all_faces += (nfaces + tris).tolist()
        nfaces += tris.shape[0]
        points_list.append(xyz)

    # the main cylinder uses the points defined independent
    # of the points n1/n2
    faces = elements_from_quad(2, ntheta)
    all_faces += faces.tolist()
    return all_faces, points_list[0], points_list[1]

def rod_faces(n1: NDArray3float,
              n2: NDArray3float,
              xform: NDArray33float,
              dim1: Dim1,
              dim2: Dim1,
              origin: str='centroid') -> tuple[Faces, np.ndarray, int]: # validated
    """defines points in a circle with triangle based end caps"""
    faces, points1, points2 = rod_setup(dim1, dim2)
    points1, points2 = move_section_origins(
        'ROD', points1, points2, dim1, dim2, origin=origin)
    points_array = _transform_points(n1, n2, points1, points2, xform)
    return faces, points_array, points_array.shape[0]

def tube_setup(dim1: Dim2, dim2: Dim2,
               ) -> tuple[np.ndarray, NDArrayN3float, NDArrayN3float]:  # validated
    """defines a rod with a hole"""
    # 4,8,12,16,... becomes 5,9,13,17,...
    ntheta = 17
    thetas = np.radians(np.linspace(0., 360., ntheta))
    npoints = ntheta * 2

    x = np.zeros(ntheta)

    points = []
    #points_list_in = []
    #points_list_out = []
    for dim in (dim1, dim2):
        radius_out, radius_in = dim

        # inner rod
        y = radius_in * np.cos(thetas)
        z = radius_in * np.sin(thetas)
        xyz2 = np.vstack([x, y, z]).T
        #points_list_in.append(xyz2)

        # outer rod
        y = radius_out * np.cos(thetas)
        z = radius_out * np.sin(thetas)
        xyz1 = np.vstack([x, y, z]).T
        #points_list_out.append(xyz1)
        xyz = np.vstack([xyz1, xyz2])
        points.append(xyz)


    # the main cylinder uses the points defined independent
    # of the inner/outer faces
    faces_n1 = elements_from_quad(2, ntheta)
    faces_n2 = faces_n1 + npoints

    #faces_n1
    #[[ 0 17 18  1]
     #[ 1 18 19  2]
     #[ 2 19 20  3]
     #[ 3 20 21  4]
     #[ 4 21 22  5]
     #[ 5 22 23  6]

    # we use slicing to link the outer surface to the
    # inner surface using quads
    #
    # we'd like to hstack the column arrays, but hstack and a
    # transpose is easier.  Presumably, a "newaxis" index would work...
    faces_out = np.vstack([
        faces_n1[:, 0],
        faces_n1[:, 3],
        faces_n2[:, 3],
        faces_n2[:, 0]]).T
    faces_in = np.vstack([
        faces_n1[:, 1],
        faces_n1[:, 2],
        faces_n2[:, 2],
        faces_n2[:, 1]]).T

    # combine everything together
    all_faces = np.vstack([faces_n1, faces_n2, faces_out, faces_in])
    return all_faces, points[0], points[1]

def tube_faces(n1: NDArray3float,
               n2: NDArray3float,
               xform: NDArray33float,
               dim1: Dim2,
               dim2: Dim2,
               origin: str='centroid') -> tuple[np.ndarray, np.ndarray, int]:  # validated
    """defines a rod with a hole"""
    faces, points1, points2 = tube_setup(dim1, dim2)
    points1, points2 = move_section_origins(
        'TUBE', points1, points2, dim1, dim2, origin=origin)
    points_array = _transform_points(n1, n2, points1, points2, xform)
    return faces, points_array, points_array.shape[0]

def bar_setup(dim1: Dim2, dim2: Dim2,
              ) -> tuple[Faces, NDArrayN3float, NDArrayN3float]:  # validated
    """
       ^y
       |
    0-----3
    |     |
    |     |----> z
    |     |
    1-----2

    """
    faces = [
        # front/back
        [0, 1, 2, 3],
        [4, 5, 6, 7],

        # 4-sides
        [0, 1, 5, 4],
        [1, 2, 6, 5],
        [2, 3, 7, 6],
        [3, 0, 4, 7],
    ]
    points = []
    for dim in (dim1, dim2):
        w, h = dim
        pointsi = np.array([
            [0.,  h/2, -w/2],   # 0
            [0., -h/2, -w/2],   # 1
            [0., -h/2,  w/2],   # 2
            [0.,  h/2,  w/2],   # 3
        ])  # 16 x 3
        points.append(pointsi)
    return faces, points[0], points[1]

def bar_faces(n1: NDArray3float, n2: NDArray3float, xform: NDArray33float,
              dim1: Dim2, dim2: Dim2,
              origin: str='centroid') -> np.ndarray:  # validated
    """builds the BAR faces"""
    unused_faces, points1, points2 = bar_setup(dim1, dim2)
    points1, points2 = move_section_origins(
        'BAR', points1, points2, dim1, dim2, origin=origin)
    points_array = _transform_points(n1, n2, points1, points2, xform)
    return points_array

def box_setup(dim1: Dim4, dim2: Dim4,
              ) -> tuple[Faces, NDArrayN3float, NDArrayN3float]:
    """
         ^ y
         |
    0---------3
    |         |
    |  4---7  |
    |  | + |  |---> z
    |  5---6  |
    |         |
    1---------2

    """
    faces = [
        # front face
        [0, 1, 5, 4],
        [1, 2, 6, 5],
        [2, 3, 7, 6],
        [3, 0, 4, 7],

        # back face
        [8, 9, 13, 12],
        [9, 10, 14, 13],
        [10, 11, 15, 14],
        [11, 8, 12, 15],

        # outer
        # around the box (counter-clockwise)
        [0, 8, 9, 1],
        [1, 9, 10, 2],
        [2, 10, 11, 3],
        [3, 11, 8, 0],

        # inner
        # backwards - I don't think this matters
        [4, 12, 13, 5],
        [5, 13, 14, 6],
        [6, 14, 15, 7],
        [7, 15, 12, 4],
    ]
    points = []
    for dim in (dim1, dim2):
        wbox, hbox, th, tw = dim
        hbox_in = hbox - 2*th
        wbox_in = wbox - 2*tw
        pointsi = np.array([
            [0., -hbox/2., wbox/2], # 0
            [0., -hbox/2, -wbox/2], # 1
            [0.,  hbox/2, -wbox/2], # 2
            [0.,  hbox/2,  wbox/2], # 3

            [0., -hbox_in/2., wbox_in/2], # 4
            [0., -hbox_in/2, -wbox_in/2], # 5
            [0.,  hbox_in/2, -wbox_in/2], # 6
            [0.,  hbox_in/2,  wbox_in/2], # 7
        ])
        points.append(pointsi)
    return faces, points[0], points[1]

def box_faces(n1: NDArray3float, n2: NDArray3float, xform: NDArray33float,
              dim1: Dim4,
              dim2: Dim4,
              origin: str='centroid') -> tuple[Faces, np.ndarray]:  # validated
    """builds the BOX faces"""
    faces, points1, points2 = box_setup(dim1, dim2)
    points1, points2 = move_section_origins(
        'BOX', points1, points2, dim1, dim2, origin=origin)
    points_array = _transform_points(n1, n2, points1, points2, xform)
    return faces, points_array

def i_setup(dim1: Dim6, dim2: Dim6):   # validated
    """
         ^y
         |
    0----------11 - y3
    |          |
    1---2  9---10 - y2
        |  |
        |  |
        |  |
    4---3  8---7 - y1
    |          |
    5-----+----6-----> z
    """
    faces = [
        # around the I (counter-clockwise)
        [0, 12, 13, 1],
        [1, 13, 14, 2],
        [2, 14, 15, 3],
        [3, 15, 16, 4],
        [4, 16, 17, 5],
        [5, 17, 18, 6],
        [6, 18, 19, 7],
        [7, 19, 20, 8],
        [8, 20, 21, 9],
        [9, 21, 22, 10,],
        [10, 22, 23, 11,],
        [11, 23, 12, 0],

        # front face
        [0, 1, 2, 9, 10, 11],
        [2, 3, 8, 9],
        [4, 5, 6, 7, 8, 3],

        # back face
        [12, 13, 14, 21, 22, 23],
        [14, 15, 20, 21],
        [16, 17, 18, 19, 20, 15],
    ]
    points = []
    for dim in (dim1, dim2):
        hall, bflange_btm, bflange_top, tweb, tflange_btm, tflange_top = dim
        hweb = hall - tflange_top - tflange_btm
        ysc = -hall / 2.  # move_section_origins places the axis

        y0 = ysc
        y1 = y0 + tflange_btm
        y2 = y1 + hweb
        y3 = y2 + tflange_top
        pointsi = np.array([
            [0., y3, -bflange_top/2],   # 0
            [0., y2, -bflange_top/2],   # 1
            [0., y2, -tweb/2,      ],   # 2
            [0., y1, -tweb/2,      ],   # 3
            [0., y1, -bflange_btm/2],   # 4
            [0., y0, -bflange_btm/2],   # 5

            [0., y0, bflange_btm/2],   # 6
            [0., y1, bflange_btm/2],   # 7
            [0., y1, tweb/2,      ],   # 8
            [0., y2, tweb/2,      ],   # 9
            [0., y2, bflange_top/2],   # 10
            [0., y3, bflange_top/2],   # 11
        ])  # 24 x 3
        points.append(pointsi)
    return faces, points[0], points[1]

def i_faces(n1: NDArray3float, n2: NDArray3float, xform: NDArray33float,
            dim1: Dim6, dim2: Dim6,
            origin: str='centroid'):  # validated
    """builds the I faces"""
    faces, points1, points2 = i_setup(dim1, dim2)
    points1, points2 = move_section_origins(
        'I', points1, points2, dim1, dim2, origin=origin)
    points_array = _transform_points(n1, n2, points1, points2, xform)
    return faces, points_array

def i1_setup(dim1: Dim4,
             dim2: Dim4) -> tuple[Faces,
                                  NDArrayN3float, NDArrayN3float]:
    """builds the I1 faces"""
    """
         ^y
         |
    0----------11 - y3
    |          |
    1---2  9---10 - y2
        |  |
        |  |
        |  |
    4---3  8---7 - y1
    |          |
    5-----+----6-----> z
    """
    faces = [
        # around the I (counter-clockwise)
        [0, 12, 13, 1],
        [1, 13, 14, 2],
        [2, 14, 15, 3],
        [3, 15, 16, 4],
        [4, 16, 17, 5],
        [5, 17, 18, 6],
        [6, 18, 19, 7],
        [7, 19, 20, 8],
        [8, 20, 21, 9],
        [9, 21, 22, 10,],
        [10, 22, 23, 11,],
        [11, 23, 12, 0],

        # front face
        [0, 1, 2, 9, 10, 11],
        [2, 3, 8, 9],
        [4, 5, 6, 7, 8, 3],

        # back face
        [12, 13, 14, 21, 22, 23],
        [14, 15, 20, 21],
        [16, 17, 18, 19, 20, 15],
    ]

    points = []
    for dim in (dim1, dim2):
        bfoot_2x, tweb, hin, hall = dim
        bflange = bfoot_2x + tweb
        bflange_top = bflange
        bflange_btm = bflange
        tflange_top = (hall - hin) / 2.
        tflange_btm = tflange_top

        hweb = hall - tflange_top - tflange_btm
        ysc = -hall / 2.  # move_section_origins places the axis

        y0 = ysc
        y1 = y0 + tflange_btm
        y2 = y1 + hweb
        y3 = y2 + tflange_top
        pointsi = np.array([
            [0., y3, -bflange_top/2],   # 0
            [0., y2, -bflange_top/2],   # 1
            [0., y2, -tweb/2,      ],   # 2
            [0., y1, -tweb/2,      ],   # 3
            [0., y1, -bflange_btm/2],   # 4
            [0., y0, -bflange_btm/2],   # 5

            [0., y0, bflange_btm/2],   # 6
            [0., y1, bflange_btm/2],   # 7
            [0., y1, tweb/2,      ],   # 8
            [0., y2, tweb/2,      ],   # 9
            [0., y2, bflange_top/2],   # 10
            [0., y3, bflange_top/2],   # 11
        ])  # 24 x 3
        points.append(pointsi)
    return faces, points[0], points[1]

def i1_faces(n1: NDArray3float,
             n2: NDArray3float,
             xform: NDArray33float,
             dim1: Dim4,
             dim2: Dim4,
             origin: str='centroid'):
    """builds the I1 faces"""
    """
         ^y
         |
    0----------11 - y3
    |          |
    1---2  9---10 - y2
        |  |
        |  |
        |  |
    4---3  8---7 - y1
    |          |
    5-----+----6-----> z
    """
    faces, points1, points2 = i1_setup(dim1, dim2)
    points1, points2 = move_section_origins(
        'I1', points1, points2, dim1, dim2, origin=origin)
    points_array = _transform_points(n1, n2, points1, points2, xform)
    return faces, points_array

def h_setup(dim1: Dim4,
            dim2: Dim4):
    """
            ^y
            |
    0----11 |  8----7
    |    |  |  |    |
    |    10----9    |
    |    |  |  |    |
    |    |  +--|----|---> z
    |    |     |    |
    |    3-----4    |
    |    |     |    |
    |    |     |    |
    1----2     5----6

          <---> dim1
    <----> 0.5*dim2
    <---------------> w_all
    """
    faces = [
        # front face
        [0, 1, 2, 3, 10, 11],
        [3, 4, 9, 10],
        [4, 5, 6, 7, 8, 9],

        # back face
        [12, 13, 14, 15, 22, 23],
        [15, 16, 21, 22],
        [16, 17, 18, 19, 20, 21],

        # around the H (counter-clockwise)
        [0, 12, 13, 1],
        [1, 13, 14, 2],
        [2, 14, 15, 3],
        [3, 15, 16, 4],
        [4, 16, 17, 5],
        [5, 17, 18, 6],
        [6, 18, 19, 7],
        [7, 19, 20, 8],
        [8, 20, 21, 9],
        [9, 21, 22, 10,],
        [10, 22, 23, 11,],
        [11, 23, 12, 0],
    ]
    points = []
    for dim in (dim1, dim2):
        winner, wouter, hall, hinner = dim
        w_all = winner + wouter

        pointsi = np.array([
            [0.,  hall/2, -w_all/2],        # 0 - upper far left
            [0., -hall/2, -w_all/2],        # 1 - lower far left
            [0., -hall/2,   -winner/2],     # 2 - lower near left
            [0., -hinner/2, -winner/2],     # 3 - lower H left
            [0., -hinner/2,  winner/2],     # 4 - lower H right
            [0., -hall/2,    winner/2],     # 5 - lower near right
            [0., -hall/2,  w_all/2],        # 6 - lower far right

            [0., hall/2,  w_all/2],        # 7  - upper far right
            [0., hall/2,    winner/2],     # 8  - upper near right
            [0., hinner/2,  winner/2],     # 9  - upper H right
            [0., hinner/2, -winner/2],     # 10 - upper H left
            [0., hall/2,   -winner/2],     # 11 - upper near left
        ])  # 24 x 3
        points.append(pointsi)
    return faces, points[0], points[1]

def h_faces(n1: NDArray3float, n2: NDArray3float, xform: NDArray33float,
               dim1: Dim4,
               dim2: Dim4,
            origin: str='centroid'):  # validated
    """builds the H faces"""
    faces, points1, points2 = h_setup(dim1, dim2)
    points1, points2 = move_section_origins(
        'H', points1, points2, dim1, dim2, origin=origin)
    points_array = _transform_points(n1, n2, points1, points2, xform)
    return faces, points_array

def chan_setup(dim1: Dim4,
               dim2: Dim4):
    """
    ^y
    |  0--------7
    |  |        |
    |  |  5-----6
    |  |  |
    +--|--|-------> z
       |  |
       |  4-----3
       |        |
       1--------2
    <----> zsc (back of the web)

       <--------> bflange
    """
    faces = [
        # front face
        [0, 5, 6, 7],
        [0, 1, 4, 5],
        [1, 2, 3, 4],

        # back face
        [8, 13, 14, 15],
        [8, 9, 12, 13],
        [9, 10, 11, 12],

        # around the C (counter-clockwise)
        [0, 8, 9, 1],
        [1, 9, 10, 2],
        [2, 10, 11, 3],
        [3, 11, 12, 4],
        [4, 12, 13, 5],
        [5, 13, 14, 6],
        [6, 14, 15, 7],
        [7, 15, 8, 0],
    ]
    points = []
    for dim in (dim1, dim2):
        bflange, hall, tweb, tflange = dim
        zsc = 0.  # back of the web; move_section_origins places the axis

        pointsi = np.array([
            [0., hall/2,  zsc], # 0
            [0., -hall/2, zsc], # 1

            [0., -hall/2,           zsc + bflange], # 2
            [0., -hall/2 + tflange, zsc + bflange], # 3
            [0., -hall/2 + tflange, zsc + tweb], # 4

            [0.,  hall/2 - tflange, zsc + tweb], # 5
            [0.,  hall/2 - tflange, zsc + bflange], # 6
            [0.,  hall/2,           zsc + bflange], # 7
        ])  # 16 x 3
        points.append(pointsi)
    return faces, points[0], points[1]

def chan_faces(n1: NDArray3float, n2: NDArray3float, xform: NDArray33float,
               dim1: Dim4,
               dim2: Dim4,
               origin: str='centroid'):  # validated
    """builds the CHAN faces"""
    faces, points1, points2 = chan_setup(dim1, dim2)
    points1, points2 = move_section_origins(
        'CHAN', points1, points2, dim1, dim2, origin=origin)
    points_array = _transform_points(n1, n2, points1, points2, xform)
    return faces, points_array

def chan1_setup(dim1: Dim4,
                dim2: Dim4) -> tuple[Faces,
                                     NDArrayN3float, NDArrayN3float]:
    """
    ^y
    |  0--------7      ^ hall
    |  |        |      |
    |  |  5-----6      |  ^
    |  |  |            |  | hweb
    +--|--|-------> z  |  |
       |  |            |  v
       |  4-----3      |  ^
       |        |      |  | tflange
       1--------2      v  v

       <--> tweb
          <-----> bflange_out
       <--------> bflange

    """
    faces = [
        # front face
        [0, 5, 6, 7],
        [0, 1, 4, 5],
        [1, 2, 3, 4],

        # back face
        [8, 13, 14, 15],
        [8, 9, 12, 13],
        [9, 10, 11, 12],

        # around the C (counter-clockwise)
        [0, 8, 9, 1],
        [1, 9, 10, 2],
        [2, 10, 11, 3],
        [3, 11, 12, 4],
        [4, 12, 13, 5],
        [5, 13, 14, 6],
        [6, 14, 15, 7],
        [7, 15, 8, 0],
    ]

    zsc = 0.  # back of the web; move_section_origins places the axis
    points = []
    for dim in (dim1, dim2):
        bflange_out, tweb, hin, hall = dim
        bflange = bflange_out + tweb
        tflange = (hall - hin) / 2.
        pointsi = np.array([
            [0., hall/2,  zsc], # 0
            [0., -hall/2, zsc], # 1

            [0., -hall/2,           zsc + bflange], # 2
            [0., -hall/2 + tflange, zsc + bflange], # 3
            [0., -hall/2 + tflange, zsc + tweb], # 4

            [0.,  hall/2 - tflange, zsc + tweb], # 5
            [0.,  hall/2 - tflange, zsc + bflange], # 6
            [0.,  hall/2,           zsc + bflange], # 7
        ])  # 16 x 3
        points.append(pointsi)
    return faces, points[0], points[1]

def chan1_faces(n1: NDArray3float, n2: NDArray3float, xform: NDArray33float,
                dim1: Dim4,
                dim2: Dim4,
                origin: str='centroid'):
    """builds the CHAN1 faces"""
    faces, points1, points2 = chan1_setup(dim1, dim2)
    points1, points2 = move_section_origins(
        'CHAN1', points1, points2, dim1, dim2, origin=origin)
    points_array = _transform_points(n1, n2, points1, points2, xform)
    return faces, points_array

def z_setup(dim1: Dim4,
            dim2: Dim4) -> tuple[Faces,
                                 NDArrayN3float, NDArrayN3float]:
    """
           ^ y
           |
    0--------7        ^ hall
    |      | |        |
    1----2 | |        |  ^
         | | |   z    |  | hin
         | +-|--->    |  |
         |   |        |  v
         |   6-----5  |
         |         |  |
         3---------4  v
         <---> tweb
             <-----> bfoot
       <-----------> bflange

    """
    faces = [
        # front face
        [0, 1, 2, 7],
        [2, 3, 6, 7],
        [3, 4, 5, 6],

        # back face
        [8, 9, 10, 15],
        [10, 11, 14, 15],
        [11, 12, 13, 14],

        # around the C (counter-clockwise)
        [0, 8, 9, 1],
        [1, 9, 10, 2],
        [2, 10, 11, 3],
        [3, 11, 12, 4],
        [4, 12, 13, 5],
        [5, 13, 14, 6],
        [6, 14, 15, 7],
        [7, 15, 8, 0],
    ]
    points = []
    for dim in (dim1, dim2):
        bfoot, tweb, hin, hall = dim
        wall = bfoot * 2. + tweb
        tflange = (hall - hin) / 2.
        pointsi = np.array([
            [0., hall/2,           -wall/2],  # 0
            [0., hall/2 - tflange, -wall/2],  # 1
            [0., hall/2 - tflange, -tweb/2],  # 2
            [0., -hall/2,          -tweb/2],  # 3
            [0., -hall/2,           wall/2], # 4
            [0., -hall/2 + tflange, wall/2], # 5
            [0., -hall/2 + tflange, tweb/2],  # 6
            [0., hall/2, tweb/2],             # 7
        ])  # 16 x 3
        points.append(pointsi)
    return faces, points[0], points[1]

def z_faces(n1: NDArray3float, n2: NDArray3float, xform: NDArray33float,
            dim1: Dim4,
            dim2: Dim4,
            origin: str='centroid'):
    """builds the Z faces"""
    faces, points1, points2 = z_setup(dim1, dim2)
    points1, points2 = move_section_origins(
        'Z', points1, points2, dim1, dim2, origin=origin)
    points_array = _transform_points(n1, n2, points1, points2, xform)
    return faces, points_array

def hexa_setup(dim1: Dim3,
               dim2: Dim3) -> tuple[Faces,
                                    NDArrayN3float, NDArrayN3float]:
    r"""
          ^ y
          |
       0-----5        ^ hall
      /   |   \       |
     /    |    \      |
    1     +-----4---z |
    \           /     |
     \         /      |
      2_______3       v
              <-> wtri
    <-----------> wall

    """
    faces = [
        # front face
        [0, 1, 2, 5],
        [5, 2, 3, 4],

        # back face
        [6, 7, 8, 11],
        [11, 8, 9, 10],

        # around the C (counter-clockwise)
        [0, 6, 7, 1],
        [1, 7, 8, 2],
        [2, 8, 9, 3],
        [3, 9, 10, 4],
        [4, 10, 11, 5],
        [5, 11, 6, 0],
    ]
    points = []
    for dim in (dim1, dim2):
        wtri, wall, hall = dim
        pointsi = np.array([
            [0., hall/2,  -wall/2 + wtri],  # 0
            [0., 0.,      -wall/2],  # 1
            [0., -hall/2, -wall/2 + wtri],  # 2
            [0., -hall/2,  wall/2 - wtri],  # 3
            [0., 0.,       wall/2], # 4
            [0., hall/2,   wall/2 - wtri], # 5
        ])  # 12 x 3
        points.append(pointsi)
    return faces, points[0], points[1]

def hexa_faces(n1: NDArray3float, n2: NDArray3float, xform: NDArray33float,
               dim1: Dim3,
               dim2: Dim3,
               origin: str='centroid') -> tuple[Faces, np.ndarray]:
    """builds the HEXA faces"""
    faces, points1, points2 = hexa_setup(dim1, dim2)
    points1, points2 = move_section_origins(
        'HEXA', points1, points2, dim1, dim2, origin=origin)
    points_array = _transform_points(n1, n2, points1, points2, xform)
    return faces, points_array

def l_setup(dim1: Dim4,
            dim2: Dim4,
            ) -> tuple[Faces, NDArrayN3float, NDArrayN3float]:
    """
       ^y
       |
    0-----5               ^ hall
    |  |  |               |
    |  |  |               |
    |  |  |               |
    |  |  4---3           |  ^ tflange
    |  +------|-------> z |  |
    1---------2           v  v

    <----> tweb
    <---------> bflange
    """
    faces = [
        # front face
        [0, 1, 4, 5],
        [1, 2, 3, 4],

        # back face
        [6, 7, 10, 11],
        [7, 8, 9, 10],

        # around the C (counter-clockwise)
        [0, 6, 7, 1],
        [1, 7, 8, 2],
        [2, 8, 9, 3],
        [3, 9, 10, 4],
        [4, 10, 11, 5],
        [5, 11, 6, 0],
    ]
    points = []
    for dim in (dim1, dim2):
        bflange, hall, tflange, tweb = dim
        pointsi = np.array([
            [0., hall - tflange/2,  -tweb/2], # 0
            [0., -tflange/2,        -tweb/2], # 1
            [0., -tflange/2, bflange - tweb/2], # 2
            [0., tflange/2,  bflange - tweb/2], # 3
            [0., tflange/2,        tweb/2], # 4
            [0., hall - tflange/2, tweb/2], # 5
        ])  # 12 x 3
        points.append(pointsi)
    return faces, points[0], points[1]

def l_faces(n1: NDArray3float, n2: NDArray3float, xform: NDArray33float,
            dim1: Dim4,
            dim2: Dim4,
            origin: str='centroid'):
    faces, points1, points2 = l_setup(dim1, dim2)
    points1, points2 = move_section_origins(
        'L', points1, points2, dim1, dim2, origin=origin)
    points_array = _transform_points(n1, n2, points1, points2, xform)
    return faces, points_array

def t_setup(dim1: Dim4,
            dim2: Dim4) -> tuple[Faces,
                                 NDArrayN3float, NDArrayN3float]:
    """
         ^ y
         |
    0----------7
    |    +     |----> z
    1---2  5---6
        |  |
        |  |
        3--4

      bflange
    <---------->

    8----------15
    |    +     |
    9---10 13--14
        |  |
        |  |
        11-12
    """
    faces = [
        # around the T (counter-clockwise)
        [0, 8, 9, 1],
        [1, 9, 10, 2],
        [2, 10, 11, 3],
        [3, 11, 12, 4],
        [4, 12, 13, 5],
        [5, 13, 14, 6],
        [6, 14, 15, 7],
        [7, 15, 8, 0],

        # front face
        [0, 1, 2, 5, 6, 7],
        [2, 3, 4, 5],

        # back face
        [8, 9, 10, 13, 14, 15],
        [10, 11, 12, 13],

        # front/back face
        #[0, 1, 2,  3,  4,  5,  6,  7],
        #[8, 9, 10, 11, 12, 13, 14, 15],
    ]
    points = []
    for dim in (dim1, dim2):
        bflange, htotal, tflange, tweb = dim
        #htotal = tflange + hweb
        pointsi = np.array([
            [0., tflange/2,  -bflange/2], # 0
            [0., -tflange/2, -bflange/2], # 1
            [0., -tflange/2, -tweb/2], # 2
            [0., -htotal+tflange/2,-tweb/2], # 3
            [0., -htotal+tflange/2, tweb/2], # 4
            [0., -tflange/2, tweb/2], # 5
            [0., -tflange/2, bflange/2], # 6
            [0.,  tflange/2, bflange/2], # 7
        ])  # 16 x 3
        points.append(pointsi)
    return faces, points[0], points[1]

def t_faces(n1: NDArray3float, n2: NDArray3float, xform: NDArray33float,
            dim1: Dim4,
            dim2: Dim4,
            origin: str='centroid'):
    """builds the T faces"""
    faces, points1, points2 = t_setup(dim1, dim2)
    points1, points2 = move_section_origins(
        'T', points1, points2, dim1, dim2, origin=origin)
    points_array = _transform_points(n1, n2, points1, points2, xform)
    return faces, points_array

def t1_setup(dim1: Dim4,
             dim2: Dim4) -> tuple[Faces,
                                  NDArrayN3float, NDArrayN3float]:
    """
                 ^ y
                 |
               6---5       ^ hall
               | | |       |
               | | |       |
    0----------7 | |       | ^
    |            +-|---> z | | tflange
    1----------2   |       | v
               |   |       |
               |   |       |
               3---4       v
    <---------><--->
     bfoot      tweb

      bflange
    <---------->

    """
    faces = [
        # front face
        [0, 1, 2, 7],
        [2, 3, 4, 5, 6, 7],

        # back face
        [8, 9, 10, 15],
        [10, 11, 12, 13, 14, 15],

        # around the T (counter-clockwise)
        [0, 8, 9, 1],
        [1, 9, 10, 2],
        [2, 10, 11, 3],
        [3, 11, 12, 4],
        [4, 12, 13, 5],
        [5, 13, 14, 6],
        [6, 14, 15, 7],
        [7, 15, 8, 0],
    ]
    points = []
    for dim in (dim1, dim2):
        hall, bfoot, tweb, tflange = dim
        #htotal = tflange + hweb
        pointsi = np.array([
            [0.,  tflange/2,  -bfoot - tweb/2], # 0
            [0., -tflange/2, -bfoot - tweb/2], # 1
            [0., -tflange/2, -tweb/2], # 2
            [0., -hall/2,    -tweb/2], # 3
            [0., -hall/2,     tweb/2], # 4
            [0.,  hall/2,     tweb/2], # 5
            [0.,  hall/2,    -tweb/2], # 6
            [0.,  tflange/2, -tweb/2], # 7
        ])  # 16 x 3
        points.append(pointsi)
    return faces, points[0], points[1]

def t1_faces(n1: NDArray3float, n2: NDArray3float, xform: NDArray33float,
             dim1: Dim4,
             dim2: Dim4,
             origin: str='centroid'):  # validated
    """builds the T1 faces"""
    faces, points1, points2 = t1_setup(dim1, dim2)
    points1, points2 = move_section_origins(
        'T1', points1, points2, dim1, dim2, origin=origin)
    points_list = []
    for nid, points in [(n1, points1), (n2, points2)]:
        pointsi = points @ xform + nid
        points_list.append(pointsi)
    return faces, np.vstack(points_list)

def t2_setup(dim1: Dim4,
             dim2: Dim4) -> tuple[Faces,
                                  NDArrayN3float, NDArrayN3float]:
    """
       <-->  tweb
         ^y
         |
       0--7    ^
       |  |    | hweb
       |  |    V
    2--1  6--5 ^ hflange
    |        |-|-->z
    3--------4 v

      bflange
    <-------->

    """
    faces = [
        # front face
        [0, 1, 6, 7],
        [1, 2, 3, 4, 5, 6],

        # back face
        [8, 9, 14, 15],
        [9, 10, 11, 12, 13, 14],

        # around the T (counter-clockwise)
        [0, 8, 9, 1],
        [1, 9, 10, 2],
        [2, 10, 11, 3],
        [3, 11, 12, 4],
        [4, 12, 13, 5],
        [5, 13, 14, 6],
        [6, 14, 15, 7],
        [7, 15, 8, 0],
    ]
    points = []
    for dim in (dim1, dim2):
        bflange, htotal, tflange, tweb = dim
        hweb = htotal - tflange
        pointsi = np.array([
            # x, y, z
            [0., hweb + tflange/2, -tweb/2],  # 0
            [0., tflange/2,        -tweb/2],  # 1
            [0., tflange/2,     -bflange/2],  # 2
            [0., -tflange/2,    -bflange/2],  # 3

            [0., -tflange/2,    bflange/2],  # 4
            [0., tflange/2,     bflange/2],  # 5
            [0., tflange/2,        tweb/2],  # 6
            [0., hweb + tflange/2, tweb/2],  # 7
        ])  # 16 x 3
        points.append(pointsi)
    return faces, points[0], points[1]

def t2_faces(n1: NDArray3float, n2: NDArray3float, xform: NDArray33float,
             dim1: Dim4,
             dim2: Dim4,
             origin: str='centroid'):  # validated
    """builds the T2 faces"""
    faces, points1, points2 = t2_setup(dim1, dim2)
    points1, points2 = move_section_origins(
        'T2', points1, points2, dim1, dim2, origin=origin)
    points_array = _transform_points(n1, n2, points1, points2, xform)
    return faces, points_array

def hat_setup(dim1: Dim4,
              dim2: Dim4) -> tuple[Faces,
                                   NDArrayN3float, NDArrayN3float]:
    """
            <--------d3------->

            0----------------11              ^   --y3
       d4   |        A        |   d4         |
     <----> +-d2-5-------6-d2-+ <---->       |   --y2
            | B  |       |  B |              | d1
     2------1----+       +----10-----9       |   --y1
     |     C     |       |     C     | t=d2  |
     3-----------4       7-----------8       v   --y0
     |
     -z0    |-z1 |-z2    |z2  |z1    |z0
    """
    faces = [
        # front face
        [1, 2, 3, 4],
        [0, 1, 4, 5],
        [0, 5, 6, 11],
        [6, 7, 10, 11],
        [7, 8, 9, 10],

        # back face
        [13, 14, 15, 16],
        [12, 13, 16, 17],
        [12, 17, 18, 23],
        [18, 19, 22, 23],
        [19, 20, 21, 22],

        # around the T (counter-clockwise)
        [0, 12, 13, 1],
        [1, 13, 14, 2],
        [2, 14, 15, 3],
        [3, 15, 16, 4],
        [4, 16, 17, 5],
        [5, 17, 18, 6],
        [6, 18, 19, 7],
        [7, 19, 20, 8],
        [8, 20, 21, 9],
        [9, 21, 22, 10,],
        [10, 22, 23, 11,],
        [11, 23, 12, 0],
    ]
    points = []
    for dim in (dim1, dim2):
        d1, d2, d3, d4 = dim
        #hall, that, wmid, bfoot
        z0 = d3/2 + d4
        z1 = d3/2.
        z2 = d3/2 - d2
        y0 = 0.
        y1 = y0 + d2
        y2 = d1 - d2
        y3 = d1
        pointsi = np.array([
            # x, y, z
            [0., y3, -z1],  # 0
            [0., y1, -z1],  # 1
            [0., y1, -z0],  # 2
            [0., y0, -z0],  # 3

            [0., y0, -z2],  # 4
            [0., y2, -z2],  # 5
            [0., y2,  z2],  # 6
            [0., y0,  z2],  # 7

            [0., y0, z0],  # 3
            [0., y1, z0],  # 2
            [0., y1, z1],  # 1
            [0., y3, z1],  # 0
        ])  # 24 x 3
        points.append(pointsi)
    return faces, points[0], points[1]

def hat_faces(n1: NDArray3float, n2: NDArray3float, xform: NDArray33float,
              dim1: Dim4,
              dim2: Dim4,
              origin: str='centroid'):
    """builds the HAT faces"""
    faces, points1, points2 = hat_setup(dim1, dim2)
    points1, points2 = move_section_origins(
        'HAT', points1, points2, dim1, dim2, origin=origin)
    points_array = _transform_points(n1, n2, points1, points2, xform)
    return faces, points_array


def bend_faces(center: NDArray3float,
               r_a: NDArray3float,
               z_axis: NDArray3float,
               radius_centroid: float,
               theta_b: float,
               rm: float,
               t: float,
               zc: float=0.0,
               narc: int=17,
               ntheta: int=17) -> tuple[Faces | np.ndarray, np.ndarray, int]:
    """
    Builds the 3D swept faces and points for a curved pipe CBEND/PBEND
    (all pipe FSI=1-6 forms, hollow ``t > 0`` or solid ``t == 0``).

    Parameters
    ----------
    center : (3,) float ndarray
        center of curvature in the basic frame
    r_a : (3,) float ndarray
        unit radial vector at end A (from center to GA)
    z_axis : (3,) float ndarray
        unit element Z axis (arc normal)
    radius_centroid : float
        radius of the line of centroids (R + RC)
    theta_b : float
        arc angle (radians)
    rm : float
        mean cross-sectional radius of the curved pipe (PBEND RM)
    t : float
        wall thickness of the curved pipe (PBEND T; 0.0 -> solid circle of radius RM)
    zc : float; default=0.0
        out-of-plane centroid offset along +Z (PBEND ZC)
    narc : int; default=17
        number of cross-section rings along the arc (narc - 1 segments)
    ntheta : int; default=17
        number of points around each circular cross-section (matching ROD/TUBE)

    Returns
    -------
    faces : list[list[int]] | (nfaces, 4) int ndarray
        polyhedron face connectivity
    points : (npoints, 3) float ndarray
        vertex coordinates in the basic frame
    npoints : int
        number of points
    """
    t_a = np.cross(z_axis, r_a)
    phi = np.linspace(0., theta_b, narc)
    e_r = np.cos(phi)[:, np.newaxis] * r_a + np.sin(phi)[:, np.newaxis] * t_a  # (narc, 3)
    ring_center = (center + zc * z_axis)[np.newaxis, :] + radius_centroid * e_r  # (narc, 3)

    thetas = np.radians(np.linspace(0., 360., ntheta))
    cos_t = np.cos(thetas)[np.newaxis, :, np.newaxis]  # (1, ntheta, 1)
    sin_t = np.sin(thetas)[np.newaxis, :, np.newaxis]  # (1, ntheta, 1)
    unit_circle = cos_t * e_r[:, np.newaxis, :] + sin_t * z_axis[np.newaxis, np.newaxis, :]

    def _sweep_ring(radius_sec: float) -> np.ndarray:
        pts = ring_center[:, np.newaxis, :] + radius_sec * unit_circle
        return pts.reshape(narc * ntheta, 3)

    is_hollow = t > 0.0 and (rm - t / 2.0) > 0.0
    if is_hollow:
        ro = rm + t / 2.0
        ri = rm - t / 2.0
        outer_pts = _sweep_ring(ro)
        inner_pts = _sweep_ring(ri)
        points = np.vstack([outer_pts, inner_pts])

        nouter = narc * ntheta
        faces_out = elements_from_quad(narc, ntheta)
        faces_in = faces_out + nouter

        j = np.arange(ntheta - 1, dtype='int32')
        cap_a = np.column_stack([j, j + 1, nouter + j + 1, nouter + j])
        off_b = (narc - 1) * ntheta
        cap_b = np.column_stack([
            off_b + j, off_b + j + 1, nouter + off_b + j + 1, nouter + off_b + j])
        faces = np.vstack([faces_out, faces_in, cap_a, cap_b])
    else:
        ro = rm if t == 0.0 else rm + t / 2.0
        points = _sweep_ring(ro)
        faces_out = elements_from_quad(narc, ntheta)

        k = np.arange(1, ntheta - 2, dtype='int32')
        cap_a = np.column_stack([np.zeros_like(k), k, k + 1])
        off_b = (narc - 1) * ntheta
        cap_b = cap_a + off_b
        faces = cap_a.tolist() + cap_b.tolist() + faces_out.tolist()

    return faces, points, points.shape[0]
