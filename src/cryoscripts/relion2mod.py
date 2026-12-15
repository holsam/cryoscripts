'''
relion2mod: convert RELION 5 subtomogram/particle coordinates to IMOD point models
'''

# Import external dependencies
import pandas as pd, typer
from dataclasses import dataclass
from pathlib import Path
from typing import Annotated

# Import internal cryoscripts objects
from cryoscripts.utils import console, imod
from cryoscripts.utils.cli import cryoscriptsCommand
from cryoscripts.utils.mrc import read_header
from cryoscripts.utils.star import (
    TomogramInfo,
    get_block,
    group_by_tomogram,
    match_tomogram_name,
    particle_coordinates,
    read_star,
    read_tomogram_info,
    tilt_series_pixel_size,
)

# relion2mod_app: Typer app for 'relion2mod' command
relion2mod_app = cryoscriptsCommand('relion2mod')

# _StarParticles: particles from one STAR file, split by tomogram, plus its optics table
@dataclass(frozen=True)
class _StarParticles:
    path: Path
    by_tomo: dict[str, pd.DataFrame]
    optics: pd.DataFrame | None

# _Options: per-run settings passed to each tomogram's conversion
@dataclass(frozen=True)
class _Options:
    outdir: Path
    apply_shifts: bool
    radius: int

# main: convert each tomogram's particles to a model and optionally open in 3dmod
@relion2mod_app.command()
def main(
    star: Annotated[
        list[Path],
        typer.Argument(help='Path to particles.star file(s).', exists=True, dir_okay=False)
    ],
    tomograms: Annotated[
        Path | None,
        typer.Option('-t', '--tomograms', help='Path to tomograms.star, for tomogram sizes and pixel sizes. Not needed when every tomogram is given with --tomo.', exists=True, dir_okay=False),
    ] = None,
    apply_shifts: Annotated[
        bool,
        typer.Option('--apply-shifts', help='Subtract rlnOrigin*Angst from the coordinates (refined positions).'),
    ] = False,
    radius: Annotated[
        int,
        typer.Option(help='Sphere radius in pixels.'),
    ] = 5,
    outdir: Annotated[
        Path,
        typer.Option('-o', '--output', help='Output directory for model files.'),
    ] = Path('mod'),
    only: Annotated[
        list[str] | None,
        typer.Option(help='only convert this rlnTomoName; repeat for several'),
    ] = None,
    tomo: Annotated[
        list[Path] | None,
        typer.Option(help='tomogram .mrc to open in 3dmod with its model; repeat for several. Size and pixel size are read from its header, so binning is handled. Only the matching tomograms are converted'),
    ] = None,
    no_open: Annotated[
        bool,
        typer.Option('--no-open', help='with --tomo, make the models but do not launch 3dmod'),
    ] = False,
) -> None:
    '''
    Convert RELION 5 subtomogram/particle coordinates to IMOD point models.
    '''
    console.set_script_name('relion2mod')
    tomo = tomo or []
    options = _Options(outdir=outdir, apply_shifts=apply_shifts, radius=radius)
    if tomograms is None and not tomo:
        console.error('give --tomograms (tomograms.star) or --tomo', exit_code=2)
    tomo_info = read_tomogram_info(tomograms) if tomograms else {}
    # read the STAR files first so --tomo paths can be matched to tomogram names
    stars = _read_particles(star)
    tomo_files = _match_tomo_files(tomo, {n for s in stars for n in s.by_tomo})
    if tomo and not tomo_files:
        console.error('none of the --tomo files matched any particles', exit_code=1)
    has_point2model = imod.has_imod()
    if not has_point2model:
        console.warning('point2model not found on PATH (try `module load imod`); writing .txt files only')
    outdir.mkdir(parents=True, exist_ok=True)
    status = 0
    to_open: list[tuple[Path, Path]] = []
    for star_particles in stars:
        for name, particles in star_particles.by_tomo.items():
            if only and name not in only:
                continue
            if tomo and name not in tomo_files:
                continue
            result = _convert_tomogram(name, particles, star_particles, options, tomo_info=tomo_info, tomo_path=tomo_files.get(name), has_point2model=has_point2model)
            if result is None:
                status = 1
            elif result is not True:
                to_open.append(result)
    if to_open and not no_open:
        for tomo_path, mod in to_open:
            try:
                imod.open_3dmod(tomo_path, mod)
                console.success(f'Opened {tomo_path.name} with {mod.name} in 3dmod')
            except FileNotFoundError:
                console.warning(f'3dmod not found on PATH. Run: 3dmod {tomo_path} {mod}')
    elif tomo and not to_open and not has_point2model:
        console.warning('No models were made because point2model is missing, so nothing was opened')
    raise typer.Exit(status)

# _convert_tomogram: write one tomogram's model
def _convert_tomogram(
    tomo: str,
    particles: pd.DataFrame,
    star: _StarParticles,
    options: _Options,
    *,
    tomo_info: dict[str, TomogramInfo],
    tomo_path: Path | None,
    has_point2model: bool,
) -> tuple[Path, Path] | bool | None:
    dims, pixel_size = _tomogram_geometry(tomo, particles, star, tomo_info=tomo_info, tomo_path=tomo_path)
    if dims is None or pixel_size is None:
        return None
    # pixel_size is the tomogram voxel size, written to the model header so tools know the scale
    try:
        coords = particle_coordinates(particles, pixel_size, dims, apply_shifts=options.apply_shifts)
    except KeyError as err:
        console.error(f'{star.path} ({tomo}): {err}')
        return None
    outside = int(((coords < 0) | (coords > dims)).any(axis=1).sum())
    if outside > 0.05 * len(coords):
        console.warning(f'{tomo}: {outside}/{len(coords)} particles fall outside {dims[0]:g} x {dims[1]:g} x {dims[2]:g} px. Check the tomogram size, pixel size and binning.')
    txt = options.outdir / f'{tomo}.txt'
    mod = options.outdir / f'{tomo}.mod'
    imod.write_points(txt, coords)
    if not has_point2model:
        cmd = ' '.join(imod.point2model_command(txt, mod, radius=options.radius, pixel_size=pixel_size))
        console.info(f'{tomo}: {len(coords)} particles -> {txt}\n    {cmd}')
        return True
    try:
        imod.run_point2model(txt, mod, radius=options.radius, pixel_size=pixel_size)
    except RuntimeError as err:
        console.error(str(err))
        return None
    console.success(f'{tomo}: {len(coords)} particles -> {mod}')
    return (tomo_path, mod) if tomo_path else True

# _tomogram_geometry: size (pixels) and pixel size of the tomogram the model is for; (None, None) on error
def _tomogram_geometry(
    tomo: str,
    particles: pd.DataFrame,
    star: _StarParticles,
    *,
    tomo_info: dict[str, TomogramInfo],
    tomo_path: Path | None,
) -> tuple[tuple[float, float, float] | None, float | None]:
    # --tomo file: header gives the size and pixel size actually being viewed
    if tomo_path:
        try:
            header = read_header(tomo_path)
        except Exception as err:
            console.error(f'{tomo_path}: {err}')
            return None, None
        if header.pixel_size <= 0:
            console.error(f'{tomo_path}: no pixel size in MRC header')
            return None, None
        return header.dims, header.pixel_size
    # otherwise tomograms.star: rlnTomoSize* is unbinned, the reconstructed volume is size / binning at pixel * binning
    if tomo not in tomo_info:
        console.error(f'{tomo}: not found in tomograms.star')
        return None, None
    info = tomo_info[tomo]
    tilt_pixel_size = tilt_series_pixel_size(particles, star.optics) or info.pixel_size
    if tilt_pixel_size is None:
        console.error(f'{tomo}: no tilt-series pixel size in the STAR files')
        return None, None
    return tuple(d / info.binning for d in info.dims), tilt_pixel_size * info.binning

# _read_particles: read each STAR file's particle and optics tables, skipping files without particles
def _read_particles(paths: list[Path]) -> list[_StarParticles]:
    stars = []
    for path in paths:
        blocks = read_star(path)
        particles = get_block(blocks, 'particles', '')
        if particles is None:
            console.error(f'{path}: no particle table found')
            continue
        stars.append(_StarParticles(path=path, by_tomo=group_by_tomogram(particles, default=path.stem), optics=get_block(blocks, 'optics')))
    return stars

# _match_tomo_files: map rlnTomoName to each --tomo file that exists and matches a name
def _match_tomo_files(paths: list[Path], names: set[str]) -> dict[str, Path]:
    tomo_files = {}
    for path in paths:
        if not path.is_file():
            console.warning(f'{path} does not exist, skipping')
            continue
        name = match_tomogram_name(path, names)
        if name is None:
            console.warning(f'{path.name} does not match any rlnTomoName in the STAR file(s), skipping')
        else:
            tomo_files[name] = path
    return tomo_files

if __name__ == '__main__':
    relion2mod_app()
