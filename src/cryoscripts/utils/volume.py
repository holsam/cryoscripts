'''
cryoscripts: volume and Fourier shell correlation utilities
'''

# Import external dependencies
import numpy as np
from scipy.ndimage import affine_transform

# centre: voxel index of the box centre, used for masks, radii and rotations
def centre(shape: tuple[int, ...]) -> np.ndarray:
    return np.array(shape) // 2


# radius_index: integer distance from the box centre for every voxel
def radius_index(shape: tuple[int, ...]) -> np.ndarray:
    grids = np.meshgrid(*[np.arange(n) for n in shape], indexing='ij')
    sq = sum((g - c) ** 2 for g, c in zip(grids, centre(shape)))
    return np.rint(np.sqrt(sq)).astype(int)


# spherical_mask: 1 inside radius, cosine fall-off over edge voxels, 0 beyond
def spherical_mask(shape: tuple[int, ...], radius: float, edge: float) -> np.ndarray:
    grids = np.meshgrid(*[np.arange(n) for n in shape], indexing='ij')
    dist = np.sqrt(sum((g - c) ** 2 for g, c in zip(grids, centre(shape))))
    mask = np.zeros(shape)
    mask[dist <= radius] = 1.0
    ramp = (dist > radius) & (dist < radius + edge)
    mask[ramp] = 0.5 * (1 + np.cos(np.pi * (dist[ramp] - radius) / edge))
    return mask


# radial_profile: mean value per integer radius, weighted by the mask
def radial_profile(vol: np.ndarray, rindex: np.ndarray, weight: np.ndarray) -> np.ndarray:
    nbin = rindex.max() + 1
    sums = np.bincount(rindex.ravel(), weights=(vol * weight).ravel(), minlength=nbin)
    counts = np.bincount(rindex.ravel(), weights=weight.ravel(), minlength=nbin)
    return sums / np.maximum(counts, 1e-12)


# residual: volume minus its own radial average
def residual(vol: np.ndarray, rindex: np.ndarray, weight: np.ndarray) -> np.ndarray:
    return vol - radial_profile(vol, rindex, weight)[rindex]


# corr: Pearson correlation of two volumes inside a boolean region
def corr(a: np.ndarray, b: np.ndarray, inside: np.ndarray) -> float:
    return float(np.corrcoef(a[inside], b[inside])[0, 1])


# fsc: Fourier shell correlation with shells of width 1/min(shape), Nyquist excluded
def fsc_curve(a: np.ndarray, b: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    fa, fb = np.fft.fftn(a), np.fft.fftn(b)
    grids = np.meshgrid(*[np.fft.fftfreq(n) for n in a.shape], indexing='ij')
    radius = np.sqrt(sum(g**2 for g in grids))
    step = 1 / min(a.shape)
    shell = np.rint(radius / step).astype(int)
    last = min(a.shape) // 2
    cross = np.bincount(shell.ravel(), weights=(fa * fb.conj()).real.ravel(), minlength=last + 1)
    pa = np.bincount(shell.ravel(), weights=(np.abs(fa) ** 2).ravel(), minlength=last + 1)
    pb = np.bincount(shell.ravel(), weights=(np.abs(fb) ** 2).ravel(), minlength=last + 1)
    fsc = cross / np.maximum(np.sqrt(pa * pb), 1e-12)
    return np.arange(1, last + 1) * step, fsc[1:last + 1]


# crossing: spatial frequency where the FSC first drops below threshold, linearly interpolated
def crossing(freq: np.ndarray, fsc: np.ndarray, threshold: float) -> float | None:
    below = np.nonzero(fsc < threshold)[0]
    if below.size == 0:
        return None
    i = below[0]
    if i == 0:
        return float(freq[0])
    f0, f1, c0, c1 = freq[i - 1], freq[i], fsc[i - 1], fsc[i]
    return float(f0 + (threshold - c0) * (f1 - f0) / (c1 - c0))


# rotate: rotate a volume about its box centre with linear interpolation
def rotate(vol: np.ndarray, matrix: np.ndarray) -> np.ndarray:
    c = centre(vol.shape)
    offset = c - matrix @ c
    return affine_transform(vol, matrix, offset=offset, order=1)
