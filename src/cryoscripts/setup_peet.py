'''
CRYOSCRIPTS: set up a PEET project for an initial subvolume average from RELION particles and tomograms
'''

# Import external dependencies
import os, shutil, subprocess, sys
import typer
from datetime import datetime
from pathlib import Path
from typing import Annotated

# Import internal cryoscripts objects
from cryoscripts.utils import console
from cryoscripts.utils.cli import cryoscriptsCommand
from cryoscripts.utils.mrc import read_header
from cryoscripts.utils.motl import has_orientation, membrane_normals, orientation_matrices, write_motl, write_rot_axes, zxz_angles
from cryoscripts.utils.star import get_block, group_by_tomogram, match_tomogram_name, particle_coordinates, read_star

# setup_peet_app: Typer app for 'setup_peet' command
setup_peet_app = cryoscriptsCommand('setup_peet')

# _ORIENTATION_PRM: settings replacing _PRM_FIXED when the particles carry orientations; yaxisType 3 takes the particle Y axis (the membrane normal) from RotAxes files, so the spin about it is dPhi and only small tilts are searched
_ORIENTATION_PRM: dict[str, str] = {
    'yaxisType': '3',
    'dPhi': '{[-180:6:180]}',  # full spin about the membrane normal
    'dTheta': '{[-6:2:6]}',  # small tilt of the normal
    'dPsi': '{[-6:2:6]}',
}

# _PRM_FIXED: PEET parameters that are the same for every initial-average run, as (key, matlab value)
_PRM_FIXED: tuple[tuple[str, str], ...] = (
    ('tiltRange', '{}'),  # no missing-wedge compensation for an initial average
    ('dPhi', '{0:1:0}'),  # no angular search
    ('dTheta', '{0:1:0}'),
    ('dPsi', '{0:1:0}'),
    ('searchRadius', '{[0]}'),
    ('lowCutoff', '{[0, 0.05]}'),
    ('hiCutoff', '{[0, 0.05]}'),
    ('duplicateShiftTolerance', '[NaN]'),
    ('duplicateAngularTolerance', '[NaN]'),
    ('alignedBaseName', "''"),
    ('debugLevel', '3'),
    ('refFlagAllTom', '1'),  # pick reference particles across all tomograms
    ('lstFlagAllTom', '1'),
    ('particlePerCPU', '4'),
    ('yaxisType', '0'),
    ('yaxisObjectNum', 'NaN'),  # obsolete in PEET
    ('yaxisContourNum', 'NaN'),  # obsolete in PEET
    ('flgWedgeWeight', '0'),
    ('sampleSphere', "'none'"),
    ('sampleInterval', 'NaN'),
    ('maskType', "'none'"),
    ('maskModelPts', '[]'),
    ('insideMaskRadius', '0'),
    ('outsideMaskRadius', 'NaN'),
    ('nWeightGroup', '0'),
    ('flgRemoveDuplicates', '0'),
    ('flgAbsValue', '1'),
    ('flgStrictSearchLimits', '0'),
    ('flgNoReferenceRefinement', '0'),
    ('flgRandomize', '0'),
    ('cylinderHeight', 'NaN'),
    ('maskBlurStdDev', 'NaN'),
    ('flgVolNamesAreTemplates', '0'),
    ('excludeList', '[]'),
    ('includeList', '[]'),
    ('flgElevationCompensation', '0'),
    ('flgFRM', '1'),
    ('flgAllowMaskedCorrelation', '0'),
    ('flgFilterRefOnly', '0'),
    ('flgSearchAlongParticleAxes', '0'),
    ('flgFPWedgeMask', '0'),
    ('yAxisSymmetry', '[]'),
    ('flgUseExtractedParticles', '0'),
    ('flgCNMasking', '1'),
    ('userCommands', '{}'),
)

# _EPE_TEMPLATE: etomo project state for a fresh project, field order as written by etomo
_EPE_TEMPLATE = '''#{stamp}
Peet.RootName={name}
Peet.RevisionNumber=1.2
PeetState.Version=1.1
PeetState.IterationListSize=1
Peet.ImageFile.ImageFilenameStyle=OLD
Peet.TiltRange=false
Peet.Reference.Particle=1
Peet.Reference.Volume=1
Peet.Reference.Multiparticle.level={ref_levels}
Peet.InitMotlFile.First=0
Peet.InitMotlFile.Last={last}
Peet.EdgeShift=1
Peet.NWeightGroup=8
Peet.CNSymmetricAveraging=2
Peet.ProjectLog.Visible=true
Peet.BrowsingDirectory={outdir}
'''

# _matlab_cells: Matlab cell array literal from strings, e.g. ['a', 'b'] -> {'a', 'b'}
def _matlab_cells(items: list[str]) -> str:
    return '{' + ', '.join(f"'{item}'" for item in items) + '}'

# _relative: path of a file as seen from the PEET project directory, without resolving symlinks
def _relative(path: Path, project: Path) -> str:
    return Path(os.path.relpath(path.absolute(), project.absolute())).as_posix()

# _render_prm: Matlab-syntax parameter file text for an initial average over every volume; init_motl is a code, or motive list filenames when orientations are given
def _render_prm(
    *, name: str, volumes: list[str], models: list[str], n_particles: int, ref_levels: int, sz_vol: int,
    init_motl: int | list[str], oriented: bool,
) -> str:
    init_value = _matlab_cells(init_motl) if isinstance(init_motl, list) else str(init_motl)
    fixed = [(key, _ORIENTATION_PRM.get(key, value)) if oriented else (key, value) for key, value in _PRM_FIXED]
    lines = [
        f'# PEET parameter file written by cryoscripts setup_peet on {datetime.now():%Y-%m-%d %H:%M}',
        '',
        f'fnVolume = {_matlab_cells(volumes)}',
        '',
        f'fnModParticle = {_matlab_cells(models)}',
        '',
        f'initMOTL = {init_value}',
        '',
        f'refThreshold = {{{n_particles}}}',
        '',
        f'reference = [{ref_levels}]',
        '',
        f"fnOutput = '{name}'",
        '',
        f'szVol = [{sz_vol}, {sz_vol}, {sz_vol}]',
        '',
        f'lstThresholds = [{n_particles}:{n_particles}:{n_particles}]',
        '',
        'flgFairReference = 1',
        '',
    ]
    lines += [f'{key} = {value}' for key, value in fixed]
    return '\n'.join(lines) + '\n'

# _render_epe: etomo project file text
def _render_epe(*, name: str, n_volumes: int, ref_levels: int, project: Path) -> str:
    return _EPE_TEMPLATE.format(
        stamp=datetime.now().strftime('%a %b %d %H:%M:%S %Z %Y'),
        name=name,
        ref_levels=ref_levels,
        last=n_volumes,
        outdir=project.absolute(),
    )

# _declared_tomograms: rlnTomoName -> .mrc path from the rlnTomoReconstructedTomogram column, for names with particles
def _declared_tomograms(path: Path, names: set[str]) -> dict[str, Path]:
    table = get_block(read_star(path), 'global', 'tomograms', '')
    if table is None or 'rlnTomoReconstructedTomogram' not in table.columns:
        console.error(f'{path}: no rlnTomoReconstructedTomogram column, so give --tomo', exit_code=2)
    declared: dict[str, Path] = {}
    for row in table.to_dict('records'):
        name = str(row['rlnTomoName'])
        if name not in names:
            continue
        mrc = Path(str(row['rlnTomoReconstructedTomogram']))
        if not mrc.is_absolute():
            mrc = path.parent / mrc  # relative paths are relative to tomograms.star
        declared[name] = mrc
    return declared

# _match_tomograms: rlnTomoName -> --tomo file, by path in tomograms.star first, then by file name
def _match_tomograms(paths: list[Path], names: set[str], declared: dict[str, Path]) -> dict[str, Path]:
    by_path = {mrc.resolve(): name for name, mrc in declared.items()}
    matched: dict[str, Path] = {}
    for path in paths:
        name = by_path.get(path.resolve()) or match_tomogram_name(path, names)
        if name is None:
            console.warning(f'{path.name} matches no tomogram with particles, skipping')
        elif name in matched:
            console.warning(f'{path.name} and {matched[name].name} both match {name}; keeping {matched[name].name}')
        else:
            matched[name] = path
    return matched

# _run_relion2mod: write one IMOD model per tomogram into model_dir using the relion2mod command
def _run_relion2mod(star: Path, tomograms: Path, tomo_links: list[Path], model_dir: Path) -> None:
    cmd = [sys.executable, '-m', 'cryoscripts.relion2mod', str(star), '-t', str(tomograms), '-o', str(model_dir), '--no-open']
    for link in tomo_links:
        cmd += ['--tomo', str(link)]
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        console.error(f'relion2mod failed:\n{result.stdout}{result.stderr}', exit_code=1)

# _check_outputs: refuse to overwrite existing project files unless asked
def _check_outputs(paths: list[Path], *, overwrite: bool) -> None:
    existing = [p for p in paths if p.is_symlink() or p.exists()]
    if existing and not overwrite:
        console.error(f'already exists: {", ".join(repr(str(p)) for p in existing)} (use --overwrite)', exit_code=1)

# _open_etomo: launch etomo on the project after confirmation
def _open_etomo(project_dir: Path, epe_name: str, *, yes: bool) -> None:
    if shutil.which('etomo') is None:
        console.warning('etomo not found on PATH (try `module load imod`)')
        return
    if not yes and not typer.confirm(f'Launch etomo on {epe_name} in {project_dir.absolute()}?'):
        console.info('not launched')
        return
    subprocess.Popen(['etomo', epe_name], cwd=project_dir)
    console.success(f'opened {epe_name} in etomo')

# main: build the project folder (particles, tomograms, models, PEET initial_model) and print the etomo command
@setup_peet_app.command()
def main(
    star: Annotated[
        Path,
        typer.Argument(help='RELION particles.star (subtomogram particles, any optics group).', exists=True, dir_okay=False),
    ],
    tomograms: Annotated[
        Path,
        typer.Option('-t', '--tomograms', help='RELION tomograms.star, copied into the project.', exists=True, dir_okay=False),
    ],
    tomo: Annotated[
        list[Path] | None,
        typer.Option('--tomo', help='Tomogram .mrc, matched to rlnTomoName by file name. Repeat once per tomogram. Default: rlnTomoReconstructedTomogram from tomograms.star.', exists=True, dir_okay=False),
    ] = None,
    project: Annotated[
        Path,
        typer.Option('-o', '--output', help='Project folder to create. PEET wants one directory per project.'),
    ] = Path('.'),
    name: Annotated[
        str | None,
        typer.Option('-n', '--name', help='PEET root name for .epe, .prm and output files. Default: name of the project folder.'),
    ] = None,
    sz_vol: Annotated[
        int,
        typer.Option('--sz-vol', help='Cubic subvolume size in voxels.', min=1),
    ] = 32,
    ref_levels: Annotated[
        int,
        typer.Option('--ref-levels', help='Binary search levels for a multiparticle reference (2 gives 4 particles).', min=0),
    ] = 2,
    init_motl: Annotated[
        int,
        typer.Option('--init-motl', help='PEET initMOTL code, used when the particles have no orientations: 0 sets all rotations to zero, 3 uses uniform random rotations.', min=0, max=4),
    ] = 0,
    ignore_orientation: Annotated[
        bool,
        typer.Option('--ignore-orientation', help='Do not use RELION orientations even if the particles have them; use --init-motl instead.'),
    ] = False,
    overwrite: Annotated[
        bool,
        typer.Option('--overwrite', help='Replace existing project files and links.'),
    ] = False,
    open_etomo: Annotated[
        bool,
        typer.Option('--open', help='After setup, launch etomo on the project. Asks first.'),
    ] = False,
    yes: Annotated[
        bool,
        typer.Option('-y', '--yes', help='Skip the confirmation for --open.'),
    ] = False,
) -> None:
    '''
    Set up a PEET project folder for an initial subvolume average, then print the etomo command to run it.
    '''
    console.set_script_name('setup_peet')
    name = name or project.absolute().name
    initial = project / 'initial_model'
    tomo_dir = project / 'tomograms'
    model_dir = project / 'model_files'

    blocks = read_star(star)
    particles = get_block(blocks, 'particles', '')
    if particles is None:
        console.error(f'{star}: no particle table found', exit_code=1)
    by_tomo = group_by_tomogram(particles, default='all')
    declared = _declared_tomograms(tomograms, set(by_tomo))
    if tomo:
        matched = _match_tomograms(tomo, set(by_tomo), declared)
    else:
        matched = {}
        for tomo_name, mrc in declared.items():
            if mrc.is_file():
                matched[tomo_name] = mrc
            else:
                console.warning(f'{tomo_name}: {mrc} not found, skipping')
    if not matched:
        console.error('no tomogram files found for tomograms with particles (give --tomo)', exit_code=1)
    # orientations are used whenever the star has them, unless told to ignore them; checked before any file is written
    oriented = not ignore_orientation and has_orientation(particles)
    if oriented:
        try:
            orientation_matrices(particles)
        except ValueError as err:
            console.error(f'{star}: {err}', exit_code=1)

    # links are named by rlnTomoName so relion2mod can match them to the particles
    links = {tomo_name: tomo_dir / f'{tomo_name}.mrc' for tomo_name in matched}
    epe = initial / f'{name}.epe'
    prm = initial / f'{name}.prm'
    _check_outputs([project / 'particles.star', project / 'tomograms.star', epe, prm, *links.values()], overwrite=overwrite)

    for directory in (project, tomo_dir, model_dir, initial):
        directory.mkdir(parents=True, exist_ok=True)
    shutil.copy2(star, project / 'particles.star')
    shutil.copy2(tomograms, project / 'tomograms.star')
    for tomo_name, mrc in matched.items():
        link = links[tomo_name]
        if link.is_symlink() or link.exists():
            link.unlink()
        link.symlink_to(mrc.absolute())

    _run_relion2mod(project / 'particles.star', project / 'tomograms.star', list(links.values()), model_dir)

    # keep only tomograms with a model; PEET pairs volumes and models by position, so both lists use the same order
    names = [n for n in matched if (model_dir / f'{n}.mod').exists()]
    missing = [n for n in matched if n not in names]
    if missing:
        console.warning(f'no .mod written for {", ".join(missing)}; left out. Needs point2model (module load imod).')
    if not names:
        console.error('no models were written, so there is nothing to set up', exit_code=1)

    n_particles = sum(len(by_tomo[n]) for n in names)
    volumes = [_relative(links[n], initial) for n in names]
    models = [_relative(model_dir / f'{n}.mod', initial) for n in names]
    # one motive list per volume, in volume order; positions match the .mod points, angles come from the star
    init_motl_files: list[str] = []
    if oriented:
        for index, n in enumerate(names, start=1):
            header = read_header(matched[n])
            if header.pixel_size <= 0:
                console.error(f'{matched[n]}: no pixel size in MRC header', exit_code=1)
            table = by_tomo[n]
            mats = orientation_matrices(table)
            motl = initial / f'{n}_InitMOTL.csv'
            write_motl(motl, particle_coordinates(table, header.pixel_size, header.dims), zxz_angles(mats))
            # PEET yaxisType 3 reads the particle Y axis (here the membrane normal) from <fnOutput>_Tom<n>_RotAxes.csv
            write_rot_axes(initial / f'{name}_Tom{index}_RotAxes.csv', membrane_normals(mats))
            init_motl_files.append(_relative(motl, initial))
    epe.write_text(_render_epe(name=name, n_volumes=len(names), ref_levels=ref_levels, project=initial))
    prm.write_text(_render_prm(
        name=name, volumes=volumes, models=models, n_particles=n_particles, ref_levels=ref_levels, sz_vol=sz_vol,
        init_motl=init_motl_files if oriented else init_motl, oriented=oriented,
    ))
    console.success(f'{len(names)} tomogram(s), {n_particles} particles -> {project.absolute()}')
    if oriented:
        console.info('orientations from star: initMOTL from particle angles, membrane normal as PEET Y axis (yaxisType 3)')
    if open_etomo:
        _open_etomo(initial, epe.name, yes=yes)
    else:
        console.info(f'run PEET with: cd {initial.absolute()} && etomo {epe.name}')
        console.info('in etomo: Subvolume Averaging (PEET) tab, then Run')
