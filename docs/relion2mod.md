# `relion2mod`

Convert RELION 5 subtomogram/particle coordinates to IMOD point models. Based on https://github.com/Phaips/rln2mod: centred coordinates in Angstrom are converted to pixels and offset by half the tomogram size, then IMOD's point2model turns the coordinates into a `.mod` file per tomogram. If `point2model` is not on `PATH`, only the `.txt` point files are written and the command to run is printed. With `--tomo`, the model can be opened over the tomogram in `3dmod`.

## Options

Option | Type | Default | Description
-- | -- | -- | --
`STAR...` | path(s) | *n/a (required)* | Path to `particles.star` file(s).
`-t`, `--tomograms` | path | *n/a* | Path to `tomograms.star`, for tomogram sizes and pixel sizes.
`--apply-shifts` | flag | *n/a* | Subtract `rlnOrigin*Angst` from the coordinates (refined positions).
`--radius` | int | `5` | Sphere radius in pixels.
`-o`, `--output` | path | `mod` | Output directory for model files.
`--only` | text, repeatable | all | Only convert this `rlnTomoName`; repeat for several.
`--tomo` | path, repeatable | *n/a* | Tomogram `.mrc` to open in `3dmod` with its model; repeat for several.
`--no-open` | flag | *n/a* | With `--tomo`, make the models but do not launch `3dmod`.

One of `--tomograms` or `--tomo` is required.

## Usage
```sh
# Convert all tomograms using sizes from `tomograms.star`:
relion2mod Refine3D/job020/run_data.star -t Tomograms/job005/tomograms.star

# Use refined positions, a larger sphere and a custom output directory:
relion2mod run_data.star -t tomograms.star --apply-shifts --radius 8 -o models

# Convert only two tomograms:
relion2mod run_data.star -t tomograms.star --only TS_01 --only TS_04

# Open a (binned) tomogram in 3dmod with its model:
relion2mod run_data.star --tomo Tomograms/job005/tomograms/rec_TS_01.mrc

# Make models for specific tomograms without opening 3dmod:
relion2mod run_data.star --tomo rec_TS_01.mrc --tomo rec_TS_02.mrc --no-open
```
