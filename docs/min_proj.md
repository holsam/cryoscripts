# `min_proj`

Create a minimum projection TIFF from a RELION 5 extracted 2D particle stack. Each input stack is projected to `<stem>_min.tiff`. If multiple stacks are provided, `montage.tiff` will also be created which contains a tiled montage of each projection.

## Options

Option | Type | Default | Description
-- | -- | -- | --
`STACKS...` | path(s) | *n/a (required)* | Input `.mrcs`/`.mrc` stack(s).
`-o`, `--out-dir` | path | next to each input | Output directory, created if missing.
`--chunk` | int (>= 1) | `256` | Number of slices to load at once.
`--no-montage` | flag | *n/a* | Do not make a montage.
`--raw-montage` | flag | *n/a* | Keep original intensities in the montage instead of per-tile contrast stretching.

## Usage
```sh
# Project a single stack (creating `particles_min.tiff`):
min_proj Extract/job012/Tomograms/tomo_001/particles.mrcs

# Project several stacks into one directory, with a montage:
min_proj Extract/job012/Tomograms/*/particles.mrcs -o min_proj_out

# Project two stacks without creating a montage, and using smaller chunks for less memory use:
min_proj stack_a.mrcs stack_b.mrcs --no-montage --chunk 64

# Project several stacks to out/ including a montage without per-tile contrast stretching:
min_proj *.mrcs -o out --raw-montage
```
