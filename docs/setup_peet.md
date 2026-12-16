# `setup_peet`

Set up a PEET project for an initial subvolume average from RELION 5 particles. Takes `particles.star`, `tomograms.star` and the tomogram `.mrc` files, copies the star files into a project folder, symlinks the tomograms, and calls [`relion2mod`](relion2mod.md) to make one IMOD model per tomogram. It then writes the PEET `.epe` and `.prm` files, with the particle count taken from `particles.star`. Only tomograms with particles are used. Tomograms without a model are left out with a warning.

## Output

```
<project>/
├── particles.star
├── tomograms.star
├── tomograms/            symlinks named <rlnTomoName>.mrc, to the tomogram .mrc files
├── model_files/          one <rlnTomoName>.mod per tomogram (plus .txt point files)
└── initial_model/
    ├── <name>.epe
    └── <name>.prm
```

Paths in the `.prm` are relative to `initial_model/`, so the project still works if the folder is moved along with its links. The symlinks point at the original `.mrc` files with absolute paths, so the project breaks if those files move.

## Options

Option | Type | Default | Description
-- | -- | -- | --
`STAR` | path | *n/a (required)* | RELION `particles.star`.
`-t`, `--tomograms` | path | *n/a (required)* | RELION `tomograms.star`, copied into the project.
`--tomo` | path, repeatable | from `tomograms.star` | Tomogram `.mrc`, matched to `rlnTomoName` by file name. Default: the `rlnTomoReconstructedTomogram` column of `tomograms.star`, with relative paths resolved from its folder. Missing files are skipped with a warning. Give `--tomo` to override.
`-o`, `--output` | path | `.` | Project folder to create. PEET wants one directory per project.
`-n`, `--name` | text | project folder name | PEET root name for the `.epe`, `.prm` and output files.
`--sz-vol` | int | `32` | Cubic subvolume size in voxels.
`--ref-levels` | int | `2` | Binary search levels for a multiparticle reference (2 gives 4 particles).
`--init-motl` | int | `0` | PEET `initMOTL` code, used only when the particles have no orientations: `0` sets all rotations to zero, `3` uses uniform random rotations.
`--ignore-orientation` | flag | *n/a* | Ignore RELION orientations in the star file and use `--init-motl` instead.
`--overwrite` | flag | *n/a* | Replace existing project files and links.
`--open` | flag | *n/a* | After setup, launch etomo on the project. Asks first.
`-y`, `--yes` | flag | *n/a* | Skip the confirmation for `--open`.

## Orientations

If the particle table has RELION orientation columns (`rlnTomoSubtomogramRot/Tilt/Psi` and/or `rlnAngleRot/Tilt/Psi`, as written by pickmix for kinds with a parent), the project uses them:

- Each volume gets `<rlnTomoName>_InitMOTL.csv`, a PEET motive list with Z-X-Z angles from the same rotation `relion2MOTL` gives. Refinement angles are composed on the right of the subtomogram angles.
- Each volume gets `<name>_Tom<n>_RotAxes.csv`, with the membrane normal (the z axis of the RELION orientation) as the particle Y axis. The `.prm` sets `yaxisType = 3`.
- The `.prm` searches the full spin about the normal (`dPhi`, 6° steps) and only ±6° of tilt (`dTheta`, `dPsi`). Edit the `_ORIENTATION_PRM` block in `setup_peet.py` to change these.

Without orientation columns the `.prm` is written exactly as before. `--ignore-orientation` forces that path.

Not verified against a PEET run: the Y-axis and Euler conventions were taken from the PEET man pages and `fromRunDataStar`, which could not be run on this machine. Check the first oriented run before trusting its averages.

## Requirements

- IMOD on `PATH` (`module load imod`), for `point2model`. Without it, no `.mod` files are written and the command stops with an error.

## Usage
```sh
# Set up a project; tomogram paths come from tomograms.star:
setup_peet Refine3D/job020/run_data.star -t Tomograms/job005/tomograms.star -o ../peet_initial

# Or give tomograms explicitly, one --tomo per tomogram:
setup_peet Refine3D/job020/run_data.star -t Tomograms/job005/tomograms.star \
    --tomo Tomograms/job005/tomograms/rec_TS_01.mrc --tomo Tomograms/job005/tomograms/rec_TS_04.mrc \
    -o ../peet_initial

# Then run PEET:
cd ../peet_initial/initial_model && etomo <name>.epe

# Set up and open etomo in one step (asks before launching):
setup_peet run_data.star -t tomograms.star --tomo rec_TS_01.mrc --open
```
