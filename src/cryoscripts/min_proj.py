'''
min_proj: minimum projection TIFF from a RELION 5 extracted 2D particle stack
'''

# Import external dependencies
import typer
from pathlib import Path
from typing import Annotated

# Import internal cryoscripts objects
from cryoscripts.utils import console
from cryoscripts.utils.cli import cryoscriptsCommand
from cryoscripts.utils.image import make_montage, write_tiff
from cryoscripts.utils.mrc import min_projection

# min_proj_app: Typer app for 'min_proj' command
min_proj_app = cryoscriptsCommand('min_proj')

# main: project each stack and optionally montage the results
@min_proj_app.command()
def main(
    stacks: Annotated[
        list[Path],
        typer.Argument(help='Input .mrcs/.mrc stack(s).', exists=True, dir_okay=False),
    ],
    outdir: Annotated[
        Path | None,
        typer.Option('-o', '--out-dir', help='Output directory (default: next to each input).', dir_okay=True),
    ] = None,
    chunk: Annotated[
        int,
        typer.Option(help='Number of slices to load at once.', min=1),
    ] = 256,
    no_montage: Annotated[
        bool,
        typer.Option('--no-montage', help='Do not make a montage.'),
    ] = False,
    raw_montage: Annotated[
        bool,
        typer.Option('--raw-montage', help='Keep original intensities in the montage instead of per-tile contrast stretching.'),
    ] = False,
) -> None:
    '''
    Create a minimum projection TIFF from a RELION 5 extracted 2D particle stack
    '''
    console.set_script_name('min_proj')
    if outdir is not None:
        outdir.mkdir(parents=True, exist_ok=True)
    status = 0
    projections = []
    for stack in console.track(stacks, 'Projecting', transient=True):
        try:
            image, pixel_size = min_projection(stack, chunk=chunk)
        except Exception as err:
            console.error(f'{stack}: {err}')
            status = 1
            continue
        out = (outdir or stack.parent) / f'{stack.stem}_min.tiff'
        write_tiff(out, image, pixel_size=pixel_size)
        projections.append(image)
        console.info(f'{stack} -> {out}  (shape {image.shape}, min {image.min():.4g}, max {image.max():.4g})')
    if len(projections) > 1 and not no_montage:
        montage_path = (outdir or stacks[0].parent) / 'montage.tiff'
        tiled = make_montage(projections, normalise_tiles=not raw_montage)
        write_tiff(montage_path, tiled)
        console.success(f'Montage of {len(projections)} projections -> {montage_path}  (shape {tiled.shape})')
    raise typer.Exit(status)

if __name__ == '__main__':
    min_proj_app()
