'''
cryoscripts: TIFF image utilities
'''

# Import external dependencies
import numpy as np, tifffile
from pathlib import Path

# write_tiff: save a 2D image as greyscale TIFF, storing the pixel size as resolution when known
def write_tiff(path: Path, image: np.ndarray, *, pixel_size: float | None = None) -> None:
    kwargs = {}
    if pixel_size is not None and pixel_size > 0:
        res = 1e4 / pixel_size  # Angstrom per pixel to pixels per micrometre
        kwargs = {'resolution': (res, res), 'resolutionunit': 'MICROMETER'}
    tifffile.imwrite(path, image, photometric='minisblack', **kwargs)

# normalise: contrast-stretch an image to [0, 1] between the given percentiles
def normalise(image: np.ndarray, *, percentiles: tuple[float, float] = (1, 99)) -> np.ndarray:
    image = image.astype(np.float32)
    lo, hi = np.percentile(image, percentiles)
    if hi <= lo:
        return np.zeros_like(image)
    return np.clip((image - lo) / (hi - lo), 0, 1)

# make_montage: tile images in a grid, centring smaller ones in the largest tile size
def make_montage(
    images: list[np.ndarray],
    *,
    cols: int | None = None,
    normalise_tiles: bool = True,
    pad: int = 4,
) -> np.ndarray:
    if not images:
        raise ValueError('no images to montage')
    cols = cols or int(np.ceil(np.sqrt(len(images))))
    rows = int(np.ceil(len(images) / cols))
    tile_h = max(im.shape[0] for im in images)
    tile_w = max(im.shape[1] for im in images)
    tiles = [normalise(im) if normalise_tiles else im.astype(np.float32) for im in images]
    # white background for normalised tiles, otherwise the global maximum
    background = 1.0 if normalise_tiles else max(float(t.max()) for t in tiles)
    canvas = np.full(
        (rows * tile_h + (rows + 1) * pad, cols * tile_w + (cols + 1) * pad),
        background,
        dtype=np.float32,
    )
    for i, tile in enumerate(tiles):
        r, c = divmod(i, cols)
        y = pad + r * (tile_h + pad) + (tile_h - tile.shape[0]) // 2
        x = pad + c * (tile_w + pad) + (tile_w - tile.shape[1]) // 2
        canvas[y:y + tile.shape[0], x:x + tile.shape[1]] = tile
    return canvas
