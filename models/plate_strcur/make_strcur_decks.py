"""
Writes identical NX decks with STRAIN(FIBER) and STRAIN(STRCUR) output.

Reference data for pyNastran.op2.tools.nodal_averaging (curvature_to_fiber);
see test_nodal_averaging.py::test_plate_curvature_to_fiber and
test_plate_strain_curvature.  The OP2s were
run with NX 2412:

    python make_strcur_decks.py .
    nastran.exe plate_fiber.bdf scr=yes
    nastran.exe plate_strcur.bdf scr=yes

The model has:
 - CQUAD4 and CTRIA3
 - PSHELL 1: default Z1/Z2; PSHELL 2: Z1=-0.03, Z2=0.08
 - ZOFFS on CQUAD4 5-8 and CTRIA3 15, 16, 19, 20
 - corner thicknesses on CQUAD4 9, 10 and CTRIA3 13
 - subcase 1: von Mises, BILIN; subcase 2: MAXS, BILIN;
   subcase 3: von Mises, centroid only (no BILIN)
"""
import argparse
from pathlib import Path
from pyNastran.bdf.bdf import BDF, CaseControlDeck

def make_deck(out_dir: Path, word: str) -> Path:
    """
    Writes plate_<word>.bdf

    Parameters
    ----------
    out_dir : Path
        the output directory
    word : str
        'FIBER' or 'STRCUR'
    """
    model = BDF(debug=None)
    model.sol = 101
    nid = 1
    for j in range(5):
        for i in range(5):
            model.add_grid(nid, [float(i), float(j), 0.])
            nid += 1
    def node(i: int, j: int) -> int:
        return 1 + i + 5 * j
    eid = 1
    # rows 0-2: CQUAD4s; cols 0-1 -> PID 1 (default Z1/Z2), cols 2-3 -> PID 2 (explicit Z1/Z2)
    # row 1 has ZOFFS
    for j in range(3):
        for i in range(4):
            pid = 1 if i < 2 else 2
            zoffset = 0.02 if j == 1 else 0.0
            # eid 9/10: variable corner thicknesses (PID 1: default Z1/Z2; PID 1 vs 2 not mixed)
            corner_t = [0.08, 0.10, 0.12, 0.10] if eid in {9, 10} else [None] * 4
            model.add_cquad4(eid, pid, [node(i, j), node(i+1, j), node(i+1, j+1), node(i, j+1)],
                             zoffset=zoffset, T1=corner_t[0], T2=corner_t[1],
                             T3=corner_t[2], T4=corner_t[3])
            eid += 1
    # row 3: CTRIA3s; the second half have ZOFFS
    for i in range(4):
        pid = 1 if i < 2 else 2
        zoffset = 0.0 if i % 2 == 0 else -0.015
        # eid 13: variable corner thicknesses
        corner_t = [0.07, 0.09, 0.11] if eid == 13 else [None] * 3
        model.add_ctria3(eid, pid, [node(i, 3), node(i+1, 3), node(i+1, 4)], zoffset=zoffset,
                         T1=corner_t[0], T2=corner_t[1], T3=corner_t[2])
        model.add_ctria3(eid+1, pid, [node(i, 3), node(i+1, 4), node(i, 4)], zoffset=zoffset)
        eid += 2
    model.add_mat1(1, 1.0e7, None, 0.3, rho=0.1)
    model.add_pshell(1, mid1=1, t=0.1, mid2=1, mid3=1)
    model.add_pshell(2, mid1=1, t=0.1, mid2=1, mid3=1, z1=-0.03, z2=0.08)

    # clamp x=0
    model.add_spc1(1, '123456', [node(0, j) for j in range(5)])
    # membrane + bending + twist + in-plane shear
    for j in range(5):
        model.add_force(2, node(4, j), 1.0, [100., 20. * (j - 2), 1.0 + 0.2 * j])
    model.add_force(2, node(4, 4), 1.0, [0., 0., 3.])
    model.add_force(2, node(4, 0), 1.0, [0., 0., -2.])
    model.add_moment(2, node(2, 2), 1.0, [0.5, -0.3, 0.2])
    model.add_pload2(2, 0.05, list(range(1, eid)))
    model.add_load(3, 1.0, [1.0], [2])

    model.add_param('POST', -2)
    model.add_param('POSTEXT', 'YES')
    out_dir.mkdir(parents=True, exist_ok=True)
    bdf_filename = out_dir / f'plate_{word.lower()}.bdf'
    model.case_control_deck = CaseControlDeck([
        f'TITLE = STRAIN({word}) validation for pyNastran nodal_averaging',
        'ECHO = NONE', 'DISP(PLOT) = ALL',
        'SUBCASE 1', '  SPC = 1', '  LOAD = 3',
        f'  STRAIN({word},BILIN,PLOT) = ALL',
        '  STRESS(BILIN,PLOT) = ALL',
        'SUBCASE 2', '  SPC = 1', '  LOAD = 3',
        f'  STRAIN({word},BILIN,MAXS,PLOT) = ALL',
        '  STRESS(BILIN,MAXS,PLOT) = ALL',
        'SUBCASE 3', '  SPC = 1', '  LOAD = 3',
        f'  STRAIN({word},PLOT) = ALL',
        '  STRESS(PLOT) = ALL',
    ])
    model.write_bdf(bdf_filename)
    return bdf_filename

def main() -> None:
    """writes plate_fiber.bdf and plate_strcur.bdf"""
    parser = argparse.ArgumentParser(description=__doc__.strip().split('\n')[0])
    parser.add_argument('out_dir', help='the output directory')
    args = parser.parse_args()
    for word in ['FIBER', 'STRCUR']:
        print(make_deck(Path(args.out_dir), word))


if __name__ == '__main__':  # pragma: no cover
    main()
