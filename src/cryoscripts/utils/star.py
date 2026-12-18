'''
CRYOSCRIPTS: STAR file utilities
'''

# Import external dependencies
import numpy as np, pandas as pd, starfile
from dataclasses import dataclass
from pathlib import Path

# TomogramInfo: per-tomogram unbinned size, tilt-series pixel size and binning from tomograms.star
@dataclass(frozen=True)
class TomogramInfo:
    name: str
    dims: tuple[float, float, float]
    pixel_size: float | None
    binning: float = 1.0

# read_star: read every block of a STAR file as a DataFrame keyed by block name
def read_star(path: Path) -> dict[str, pd.DataFrame]:
    blocks = starfile.read(path, always_dict=True)
    # key-value blocks come back as dicts; make them one-row tables so every block looks the same
    return {
        name: block if isinstance(block, pd.DataFrame) else pd.DataFrame([block])
        for name, block in blocks.items()
    }

# get_block: first block present out of several candidate names, or None
def get_block(blocks: dict[str, pd.DataFrame], *names: str) -> pd.DataFrame | None:
    for name in names:
        if name in blocks and not blocks[name].empty:
            return blocks[name]
    return None

# first_column: first of several candidate column names present in a table, or None
def first_column(table: pd.DataFrame, *names: str) -> str | None:
    for name in names:
        if name in table.columns:
            return name
    return None

# group_by_tomogram: split a particle table into one table per tomogram (or micrograph)
def group_by_tomogram(particles: pd.DataFrame, *, default: str = 'all') -> dict[str, pd.DataFrame]:
    column = first_column(particles, 'rlnTomoName', 'rlnMicrographName')
    if column is None:
        return {default: particles}
    return {str(name): table for name, table in particles.groupby(column, sort=False)}

# tilt_series_pixel_size: tilt-series pixel size for a particle table
def tilt_series_pixel_size(particles: pd.DataFrame, optics: pd.DataFrame | None = None) -> float | None:
    column = 'rlnTomoTiltSeriesPixelSize'
    if column in particles.columns:
        return float(particles[column].iloc[0])
    if optics is None or column not in optics.columns:
        return None
    if 'rlnOpticsGroup' in particles.columns and 'rlnOpticsGroup' in optics.columns:
        match = optics.loc[optics['rlnOpticsGroup'] == particles['rlnOpticsGroup'].iloc[0], column]
        if not match.empty:
            return float(match.iloc[0])
    return float(optics[column].iloc[0])

# read_tomogram_info: per-tomogram size and pixel size from RELION's tomograms.star
def read_tomogram_info(path: Path) -> dict[str, TomogramInfo]:
    table = get_block(read_star(path), 'global', 'tomograms', '')
    if table is None:
        raise ValueError(f'no tomogram table found in {path!r}')
    size_columns = [f'rlnTomoSize{axis}' for axis in 'XYZ']
    if 'rlnTomoName' not in table.columns or not set(size_columns) <= set(table.columns):
        raise ValueError(f'{path!r} is missing rlnTomoName or rlnTomoSize* columns')
    info = {}
    for row in table.itertuples(index=False):
        row = row._asdict()
        pixel_size = row.get('rlnTomoTiltSeriesPixelSize')
        binning = row.get('rlnTomoTomogramBinning')
        info[row['rlnTomoName']] = TomogramInfo(
            name=row['rlnTomoName'],
            dims=tuple(float(row[c]) for c in size_columns),
            pixel_size=float(pixel_size) if pixel_size is not None and pd.notna(pixel_size) else None,
            binning=float(binning) if binning is not None and pd.notna(binning) else 1.0, # tomogram voxel = tilt-series pixel * binning
        )
    return info

# particle_coordinates: particle centres in tomogram pixels, shape (N, 3) using IMOD convention (origin in corner)
def particle_coordinates(
    particles: pd.DataFrame,
    pixel_size: float,
    dims: tuple[float, float, float],
    *,
    apply_shifts: bool = False,
) -> np.ndarray:
    centred = [f'rlnCenteredCoordinate{axis}Angst' for axis in 'XYZ']
    if set(centred) <= set(particles.columns):
        angst = particles[centred].to_numpy(dtype=float)
        if apply_shifts:
            # refined position = centred coordinate - origin shift
            for i, axis in enumerate('XYZ'):
                column = f'rlnOrigin{axis}Angst'
                if column in particles.columns:
                    angst[:, i] -= particles[column].fillna(0.0).to_numpy(dtype=float)
        return angst / pixel_size + np.asarray(dims, dtype=float) / 2.0
    # candidate-extraction style files carry plain pixel coordinates
    plain = [f'rlnCoordinate{axis}' for axis in 'XYZ']
    if set(plain) <= set(particles.columns):
        return particles[plain].to_numpy(dtype=float)
    raise KeyError('no rlnCenteredCoordinate*Angst or rlnCoordinate* columns found')

# match_tomogram_name: longest rlnTomoName that prefixes a tomogram file's stem
def match_tomogram_name(path: Path, names: set[str] | list[str]) -> str | None:
    stem = path.stem
    best = None
    for name in names:
        if stem == name or (stem.startswith(name) and not stem[len(name)].isalnum()):
            if best is None or len(name) > len(best):
                best = name
    return best

# count_particles_by_tomogram: particles per tomogram from a RELION particles.star, keyed by rlnTomoName
def count_particles_by_tomogram(path: Path) -> dict[str, int]:
    particles = get_block(read_star(path), 'particles')
    if particles is None:
        raise ValueError(f'{path!r}: no particles block')
    return {str(name): int(count) for name, count in particles['rlnTomoName'].value_counts().items()}
