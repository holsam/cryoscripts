'''
CRYOSCRIPTS: tests for PEET motive list angle conversion
'''

# Import external dependencies
import numpy as np, pandas as pd
from pathlib import Path

# Import internal cryoscripts objects
from cryoscripts.utils.motl import _rot_x, _rot_z, membrane_normals, orientation_matrices, write_motl, zxz_angles


# _pickmix_normal: unit normal pickmix writes for a (rot, tilt) pair, i.e. Rz(rot) Ry(tilt) z
def _pickmix_normal(rot: float, tilt: float) -> np.ndarray:
    r, t = np.radians(rot), np.radians(tilt)
    return np.array([np.sin(t) * np.cos(r), np.sin(t) * np.sin(r), np.cos(t)])


# test_zxz_recomposes: Rz(z1) Rx(x) Rz(z2) rebuilds the input matrix for generic and gimbal-lock angles
def test_zxz_recomposes() -> None:
    particles = pd.DataFrame({
        'rlnTomoSubtomogramRot': [30.0, -45.0, 120.0, 0.0, 10.0],
        'rlnTomoSubtomogramTilt': [60.0, 90.0, 150.0, 0.0, 180.0],
        'rlnTomoSubtomogramPsi': [10.0, -70.0, 5.0, 0.0, 33.0],
    })
    mats = orientation_matrices(particles)
    z1, x, z2 = zxz_angles(mats).T
    rebuilt = _rot_z(z1) @ _rot_x(x) @ _rot_z(z2)
    assert np.allclose(rebuilt, mats, atol=1e-9)


# test_normal_matches_pickmix: the z column of the composed matrix is the membrane normal pickmix derived from the parent geometry
def test_normal_matches_pickmix() -> None:
    particles = pd.DataFrame({
        'rlnTomoSubtomogramRot': [30.0, -120.0],
        'rlnTomoSubtomogramTilt': [60.0, 25.0],
        'rlnTomoSubtomogramPsi': [0.0, 0.0],
    })
    normals = membrane_normals(orientation_matrices(particles))
    for row, (rot, tilt) in zip(normals, [(30.0, 60.0), (-120.0, 25.0)]):
        assert np.allclose(row, _pickmix_normal(rot, tilt), atol=1e-9)


# test_no_orientation_is_none: a table without orientation columns gives no matrices, so the old path is used
def test_no_orientation_is_none() -> None:
    assert orientation_matrices(pd.DataFrame({'rlnCoordinateX': [1.0]})) is None


# test_refinement_composes_on_right: refinement angles apply in the subtomogram frame, so a zero refinement leaves the subtomogram orientation unchanged
def test_refinement_composes_on_right() -> None:
    base = pd.DataFrame({
        'rlnTomoSubtomogramRot': [30.0], 'rlnTomoSubtomogramTilt': [60.0], 'rlnTomoSubtomogramPsi': [10.0],
        'rlnAngleRot': [0.0], 'rlnAngleTilt': [0.0], 'rlnAnglePsi': [0.0],
    })
    sub_only = orientation_matrices(base[['rlnTomoSubtomogramRot', 'rlnTomoSubtomogramTilt', 'rlnTomoSubtomogramPsi']])
    assert np.allclose(orientation_matrices(base), sub_only, atol=1e-12)


# test_motl_header_and_pindex: motive list has the PEET header line, 20 columns, and 1-based pIndex per row
def test_motl_header_and_pindex(tmp_path: Path) -> None:
    path = tmp_path / 'x_InitMOTL.csv'
    write_motl(path, np.array([[10.0, 60.0, 30.0], [0.0, 0.0, 0.0]]))
    lines = path.read_text().splitlines()
    assert lines[0].split(',')[3] == 'pIndex' and len(lines[0].split(',')) == 20
    assert len(lines) == 3
    rows = [line.split(',') for line in lines[1:]]
    assert [int(r[3]) for r in rows] == [1, 2]
    assert len(rows[0]) == 20
    assert float(rows[0][16]) == 10.0 and float(rows[0][17]) == 30.0 and float(rows[0][18]) == 60.0


if __name__ == '__main__':
    test_zxz_recomposes()
    test_normal_matches_pickmix()
    test_no_orientation_is_none()
    test_refinement_composes_on_right()
    print('motl ok')
