'''
cryoscripts: IMOD utilities
'''

# Import external dependencies
import numpy as np, shutil, subprocess
from pathlib import Path

# write_points: write (N, 3) coordinates as a whitespace-separated point file for point2model
def write_points(path: Path, coords: np.ndarray) -> None:
    np.savetxt(path, coords, fmt='%.2f')

# point2model_command: point2model command line for a point file, as a list of arguments; pixel_size (Angstrom) goes in the model header
def point2model_command(points: Path, model: Path, *, radius: int = 5, pixel_size: float | None = None) -> list[str]:
    cmd = ['point2model', '-scat', '-sphere', str(radius), '-input', str(points), '-output', str(model)]
    if pixel_size is not None:
        cmd += ['-pixel', f'{pixel_size:g} {pixel_size:g} {pixel_size:g}'] # one quoted triple, point2model rejects separate values
    return cmd

# run_point2model: make a .mod from a point file
def run_point2model(points: Path, model: Path, *, radius: int = 5, pixel_size: float | None = None) -> None:
    executable = shutil.which('point2model')
    if executable is None:
        raise FileNotFoundError('point2model not found on PATH') # raise if point2model is missing
    cmd = point2model_command(points, model, radius=radius, pixel_size=pixel_size)
    result = subprocess.run([executable, *cmd[1:]], capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(f'point2model failed for {points!r}:\n{result.stderr}')  # raise if point2model fails

# open_3dmod: launch 3dmod on a tomogram with optional models, without waiting
def open_3dmod(tomogram: Path, *models: Path) -> None:
    executable = shutil.which('3dmod')
    if executable is None:
        raise FileNotFoundError('3dmod not found on PATH (try `module load imod`)')
    subprocess.Popen([executable, str(tomogram), *map(str, models)])

# has_imod: whether IMOD programs are on PATH
def has_imod() -> bool:
    return shutil.which('point2model') is not None
