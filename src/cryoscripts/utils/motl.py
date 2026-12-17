'''
CRYOSCRIPTS: PEET motive lists and membrane-normal axes from RELION particle orientations
'''

# Import external dependencies
import numpy as np, pandas as pd
from pathlib import Path

# _SUBTOMO_COLUMNS: RELION subtomogram orientation, Z-Y-Z degrees (pickmix writes the membrane normal here)
_SUBTOMO_COLUMNS = ('rlnTomoSubtomogramRot', 'rlnTomoSubtomogramTilt', 'rlnTomoSubtomogramPsi')

# _REFINE_COLUMNS: RELION refinement offset, Z-Y-Z degrees, applied in the subtomogram frame
_REFINE_COLUMNS = ('rlnAngleRot', 'rlnAngleTilt', 'rlnAnglePsi')

# _rot_z: stack of rotation matrices about z for angles in degrees, shape (N, 3, 3)
def _rot_z(deg: np.ndarray) -> np.ndarray:
    t = np.radians(deg)
    c, s, z, o = np.cos(t), np.sin(t), np.zeros_like(t), np.ones_like(t)
    return np.stack([np.stack([c, -s, z], -1), np.stack([s, c, z], -1), np.stack([z, z, o], -1)], -2)

# _rot_x: stack of rotation matrices about x for angles in degrees, shape (N, 3, 3)
def _rot_x(deg: np.ndarray) -> np.ndarray:
    t = np.radians(deg)
    c, s, z, o = np.cos(t), np.sin(t), np.zeros_like(t), np.ones_like(t)
    return np.stack([np.stack([o, z, z], -1), np.stack([z, c, -s], -1), np.stack([z, s, c], -1)], -2)

# _rot_y: stack of rotation matrices about y for angles in degrees, shape (N, 3, 3)
def _rot_y(deg: np.ndarray) -> np.ndarray:
    t = np.radians(deg)
    c, s, z, o = np.cos(t), np.sin(t), np.zeros_like(t), np.ones_like(t)
    return np.stack([np.stack([c, z, s], -1), np.stack([z, o, z], -1), np.stack([-s, z, c], -1)], -2)

# _zyz_matrices: Rz(rot) Ry(tilt) Rz(psi) for RELION Z-Y-Z angles in degrees, shape (N, 3, 3); its z column is the image of the z axis
def _zyz_matrices(rot: np.ndarray, tilt: np.ndarray, psi: np.ndarray) -> np.ndarray:
    return _rot_z(rot) @ _rot_y(tilt) @ _rot_z(psi)

# _angles: (N, 3) values of the given columns, or None when none are present; partial sets are an error
def _angles(particles: pd.DataFrame, columns: tuple[str, str, str]) -> np.ndarray | None:
    present = [c in particles.columns for c in columns]
    if not any(present):
        return None
    if not all(present):
        raise ValueError(f'orientation columns incomplete: need all of {", ".join(columns)}')
    values = particles[list(columns)].to_numpy(dtype=float)
    if np.isnan(values).any():
        raise ValueError(f'orientation columns {", ".join(columns)} have missing values')
    return values

# has_orientation: True when the particle table carries any RELION orientation columns
def has_orientation(particles: pd.DataFrame) -> bool:
    return any(c in particles.columns for c in _SUBTOMO_COLUMNS + _REFINE_COLUMNS)

# orientation_matrices: per-particle rotation matrices (N, 3, 3) from subtomogram angles composed with refinement angles, or None when the table has no orientation
def orientation_matrices(particles: pd.DataFrame) -> np.ndarray | None:
    if not has_orientation(particles):
        return None
    sub = _angles(particles, _SUBTOMO_COLUMNS)
    refine = _angles(particles, _REFINE_COLUMNS)
    n = len(particles)
    # refinement angles are relative to the subtomogram frame, so they multiply on the right
    mats = _zyz_matrices(*sub.T) if sub is not None else np.broadcast_to(np.eye(3), (n, 3, 3)).copy()
    if refine is not None:
        mats = mats @ _zyz_matrices(*refine.T)
    return mats

# membrane_normals: unit vectors (N, 3) the z axis of each orientation is turned onto, which is the pickmix membrane normal
def membrane_normals(mats: np.ndarray) -> np.ndarray:
    return mats[:, :, 2]

# zxz_angles: Z1, X, Z2 Euler angles in degrees (N, 3) for rotation matrices, the same transform as relion2MOTL's default output
def zxz_angles(mats: np.ndarray) -> np.ndarray:
    r = mats
    beta = np.arccos(np.clip(r[:, 2, 2], -1.0, 1.0))
    sin_beta = np.sin(beta)
    # general case: R = Rz(z1) Rx(x) Rz(z2)
    z1 = np.arctan2(r[:, 0, 2], -r[:, 1, 2])
    z2 = np.arctan2(r[:, 2, 0], r[:, 2, 1])
    # gimbal lock (x = 0 or 180): only z1 + z2 (or z1 - z2) is defined, so put it all in z1
    degenerate = sin_beta < 1e-9
    z1 = np.where(degenerate, np.arctan2(r[:, 1, 0], r[:, 0, 0]), z1)
    z2 = np.where(degenerate, 0.0, z2)
    return np.degrees(np.stack([z1, beta, z2], axis=1))

# motl_rows: 20-column PEET motive list rows (N, 20); only the Euler angles (17-19) and positions (8-10) are filled, the rest are zero
def motl_rows(coords: np.ndarray, zxz: np.ndarray) -> np.ndarray:
    rows = np.zeros((len(coords), 20))
    rows[:, 7:10] = coords
    rows[:, 16] = zxz[:, 0]  # Z1 (column 17)
    rows[:, 17] = zxz[:, 2]  # Z2 (column 18)
    rows[:, 18] = zxz[:, 1]  # X (column 19)
    return rows

# write_motl: write a PEET motive list csv, one row per particle with no header
def write_motl(path: Path, coords: np.ndarray, zxz: np.ndarray) -> None:
    np.savetxt(path, motl_rows(coords, zxz), delimiter=',', fmt='%.4f')

# write_rot_axes: write a PEET rotation-axes csv, one tomogram-space x,y,z row per particle
def write_rot_axes(path: Path, normals: np.ndarray) -> None:
    np.savetxt(path, normals, delimiter=',', fmt='%.6f')
