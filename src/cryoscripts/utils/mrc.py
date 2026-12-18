'''
cryoscripts: MRC file utilities
'''

# Import external dependencies
import mrcfile, numpy as np
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path

# MrcHeader: dimensions (nx, ny, nz) and pixel size in Angstrom from an MRC header
@dataclass(frozen=True)
class MrcHeader:
    dims: tuple[int, int, int]
    pixel_size: float

# load_volume: read an MRC volume fully into memory as float64
def load_volume(path: Path) -> np.ndarray:
    with mrcfile.open(path, permissive=True) as mrc:
        return np.asarray(mrc.data, dtype=np.float64).copy()

# read_header: dimensions and pixel size without loading data
def read_header(path: Path) -> MrcHeader:
    # permissive so slightly off headers still open
    with mrcfile.open(path, mode='r', header_only=True, permissive=True) as mrc:
        header = mrc.header
        dims = (int(header.nx), int(header.ny), int(header.nz))
        pixel_size = float(mrc.voxel_size.x)
    if min(dims) <= 0:
        raise ValueError(f'{path!r}: implausible dimensions {dims[0]} x {dims[1]} x {dims[2]}')
    return MrcHeader(dims=dims, pixel_size=pixel_size)

# iter_chunks: yield float32 blocks of up to `chunk` slices from a memory-mapped stack
def iter_chunks(path: Path, *, chunk: int = 256) -> Iterator[np.ndarray]:
    with mrcfile.mmap(path, mode='r', permissive=True) as mrc:
        data = mrc.data
        if data.ndim == 2:
            yield np.asarray(data, dtype=np.float32)[np.newaxis]
            return
        if data.ndim != 3:
            raise ValueError(f'{path!r}: expected a 2D or 3D array, got shape {data.shape}')
        for start in range(0, data.shape[0], chunk):
            yield np.asarray(data[start:start + chunk], dtype=np.float32)

# min_projection: per-pixel minimum over stack axis, worked through in chunks so large stacks stay out of RAM
def min_projection(path: Path, *, chunk: int = 256) -> tuple[np.ndarray, float]:
    result: np.ndarray | None = None
    for block in iter_chunks(path, chunk=chunk):
        block_min = block.min(axis=0)
        result = block_min if result is None else np.minimum(result, block_min)
    assert result is not None  # iter_chunks always yields at least once or raises
    return result, read_header(path).pixel_size
