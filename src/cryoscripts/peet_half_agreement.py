'''
peet_half_agreement: split a PEET .prm into two halves, average them, and test whether the halves agree beyond radial symmetry
'''

# Import external dependencies
import numpy as np, os, shlex, subprocess, typer
import shlex
import subprocess
from pathlib import Path
from scipy.spatial.transform import Rotation
from typing import Annotated

# Import internal cryoscripts objects
from cryoscripts.utils import console
from cryoscripts.utils.cli import cryoscriptsCommand
from cryoscripts.utils.mrc import load_volume
from cryoscripts.utils.prm import matlab_cell, matlab_vector, read_strings, read_value, set_assignment
from cryoscripts.utils.star import count_particles_by_tomogram
from cryoscripts.utils.volume import corr, crossing, fsc_curve, radius_index, residual, rotate, spherical_mask

# peet_half_agreement_app: Typer app for 'peet_half_agreement' command
peet_half_agreement_app = cryoscriptsCommand('peet_half_agreement')


# _split_indices: 1-based particle indices for each half under odd-even or random splitting
def _split_indices(n: int, split: str, seed: int) -> tuple[list[int], list[int]]:
    if split == 'odd-even':
        return list(range(1, n + 1, 2)), list(range(2, n + 1, 2))
    # random: shuffle, then cut so half A gets the extra particle when n is odd
    order = np.random.default_rng(seed).permutation(np.arange(1, n + 1))
    cut = (n + 1) // 2
    return sorted(int(i) for i in order[:cut]), sorted(int(i) for i in order[cut:])


# _read_counts: particles per IMOD model from a 'model<whitespace>count' file, keyed by model basename
def _read_counts(path: Path) -> dict[str, int]:
    counts: dict[str, int] = {}
    for line in path.read_text().splitlines():
        if not line.strip() or line.lstrip().startswith('#'):
            continue
        name, count = line.split()[:2]
        counts[Path(name).stem] = int(count)
    return counts

# _assign_tomograms: greedy balance, largest first, into the half with fewer particles so far
def _assign_tomograms(counts: list[int]) -> tuple[list[int], list[int]]:
    half_a: list[int] = []
    half_b: list[int] = []
    total_a = total_b = 0
    for i in sorted(range(len(counts)), key=lambda i: (-counts[i], i)):
        if total_a <= total_b:
            half_a.append(i)
            total_a += counts[i]
        else:
            half_b.append(i)
            total_b += counts[i]
    return sorted(half_a), sorted(half_b)


# _rebase: entry relative to the original prm directory, re-expressed relative to new_dir
def _rebase(entry: str, old_dir: Path, new_dir: Path) -> str:
    absolute = os.path.normpath(old_dir / entry)
    return Path(os.path.relpath(absolute, new_dir)).as_posix()

# _write_half: write one half's .prm into its own directory, returning its path and output name
def _write_half(
    *,
    text: str,
    original: str,
    prm: Path,
    work: Path,
    label: str,
    n_half: int,
    volumes: list[str],
    models: list[str],
    include: list[int],
) -> tuple[Path, str]:
    half_dir = work / f'half{label}'
    half_dir.mkdir(parents=True, exist_ok=True)
    fn_output = f'{original}_half{label}'
    text = set_assignment(text, 'fnOutput', f"'{fn_output}'")
    text = set_assignment(text, 'lstThresholds', f'[{n_half}:{n_half}:{n_half}]')
    # refThreshold is brace-wrapped in PEET files ({322}); keep that style
    text = set_assignment(text, 'refThreshold', f'{{{n_half}}}')
    text = set_assignment(text, 'fnVolume', matlab_cell([_rebase(v, prm.parent, half_dir) for v in volumes]))
    text = set_assignment(text, 'fnModParticle', matlab_cell([_rebase(m, prm.parent, half_dir) for m in models]))
    text = set_assignment(text, 'includeList', matlab_vector(include))
    out = half_dir / f'{prm.stem}_half{label}.prm'
    out.write_text(text)
    return out, fn_output

# _run_average: run the averaging command in the prm's directory and return the single average it writes
def _run_average(command: str, prm: Path, fn_output: str) -> Path:
    # clear averages left by an earlier run, so the glob below finds only this run's output
    for stale in prm.parent.glob(f'{fn_output}_AvgVol_*.mrc'):
        stale.unlink()
    argv = [part.replace('{prm}', prm.name) for part in shlex.split(command)]
    subprocess.run(argv, cwd=prm.parent, check=True)
    hits = sorted(prm.parent.glob(f'{fn_output}_AvgVol_*.mrc'))
    if len(hits) != 1:
        console.error(f'expected one average for {fn_output!r}, found {len(hits)}', exit_code=1)
    return hits[0]

# _analyse: FSC, residual correlation and random-rotation null for two half-averages
def _analyse(
    a: np.ndarray, b: np.ndarray, *, mask: np.ndarray, voxel: float, n_rot: int, seed: int
) -> dict[str, object]:
    rindex = radius_index(a.shape)
    inside = mask > 0.5
    ma, mb = a * mask, b * mask
    freq, fsc = fsc_curve(ma, mb)
    res_a = residual(ma, rindex, mask)
    res_b = residual(mb, rindex, mask)
    observed = corr(res_a, res_b, inside)
    mats = Rotation.random(num=n_rot, random_state=seed).as_matrix()
    null = np.array([corr(res_a, rotate(res_b, m), inside) for m in mats])
    p_value = (np.sum(null >= observed) + 1) / (n_rot + 1)
    return {
        'freq': freq,
        'fsc': fsc,
        'fsc_05': crossing(freq, fsc, 0.5),
        'fsc_0143': crossing(freq, fsc, 0.143),
        'voxel': voxel,
        'observed': observed,
        'null_mean': float(null.mean()),
        'null_sd': float(null.std(ddof=1)),
        'p_value': float(p_value),
        'n_rot': n_rot,
    }

# _resolution: Angstrom for a spatial frequency, or 'n/a' when the crossing is missing
def _resolution(freq: float | None, voxel: float) -> str:
    if freq is None or freq <= 0:
        return 'n/a'
    return f'{voxel / freq:.1f} A'

# _write_report: plain-text summary and per-shell FSC table
def _write_report(result: dict[str, object], out_dir: Path, names: tuple[str, str]) -> Path:
    out_dir.mkdir(parents=True, exist_ok=True)
    voxel = float(result['voxel'])
    lines = [
        f'half A: {names[0]}',
        f'half B: {names[1]}',
        f'FSC 0.5 crossing:   {_resolution(result["fsc_05"], voxel)}',
        f'FSC 0.143 crossing: {_resolution(result["fsc_0143"], voxel)}',
        f'residual correlation (observed): {result["observed"]:.4f}',
        f'null over {result["n_rot"]} random rotations: mean {result["null_mean"]:.4f}, sd {result["null_sd"]:.4f}',
        f'empirical p-value: {result["p_value"]:.4f}',
        '',
        'FSC is between unaligned averages: read the 0.143 crossing as a guide to low-pass, not a resolution claim.',
    ]
    report = out_dir / 'halves_report.txt'
    report.write_text('\n'.join(lines) + '\n')
    table = ['freq_cycles_per_voxel,resolution_A,fsc']
    for f, c in zip(result['freq'], result['fsc']):
        table.append(f'{f:.5f},{voxel / f:.2f},{c:.5f}')
    (out_dir / 'fsc.csv').write_text('\n'.join(table) + '\n')
    return report

# main: build two half .prm files in their own directories, average each, then test agreement between the halves
@peet_half_agreement_app.command()
def main(
    *,
    prm: Annotated[Path, typer.Argument(help='Original PEET .prm file.', exists=True, dir_okay=False)],
    split: Annotated[str, typer.Option(help='Split: odd-even, random or by-tomogram.')] = 'by-tomogram',
    particle_counts: Annotated[
        Path | None,
        typer.Option(help='by-tomogram: text file with one "<model.mod> <count>" line per tomogram.', exists=True, dir_okay=False),
    ] = None,
    particles_star: Annotated[
        Path | None,
        typer.Option(help='by-tomogram: RELION particles.star; counts come from rlnTomoName.', exists=True, dir_okay=False),
    ] = None,
    seed: Annotated[int, typer.Option(help='Seed for random split and null rotations.')] = 1,
    n_particles: Annotated[
        int | None,
        typer.Option(help='Total particles (default: refThreshold from the .prm).'),
    ] = None,
    peet_command: Annotated[
        str, typer.Option(help='Averaging command; {prm} is replaced by the half .prm name.')
    ] = 'averageAll {prm}',
    voxel: Annotated[float, typer.Option(help='Voxel size of the averages in Angstrom.')] = 5.36,
    mask_radius: Annotated[float, typer.Option(help='Mask radius in voxels.')] = 12.0,
    mask_edge: Annotated[float, typer.Option(help='Mask edge width in voxels.')] = 3.0,
    n_rotations: Annotated[int, typer.Option(help='Random rotations for the null.')] = 200,
    print_only: Annotated[
        bool, typer.Option(help='Write the half .prm files and print the commands; do not run them.')
    ] = False,
) -> None:
    if split not in ('odd-even', 'random', 'by-tomogram'):
        console.error(f'unknown split {split!r}; use odd-even, random or by-tomogram', exit_code=2)
    if split == 'by-tomogram' and particle_counts is None and particles_star is None:
        console.error('by-tomogram needs --particles-star or --particle-counts', exit_code=2)

    prm = prm.resolve()
    text = prm.read_text()
    original = str(read_value(text, 'fnOutput') or '').strip("'")
    if not original:
        console.error('fnOutput not found in .prm', exit_code=2)
    n = n_particles
    if n is None:
        ref = (read_value(text, 'refThreshold') or '').strip('{} ')
        if not ref.isdigit():
            console.error('refThreshold not a plain integer; pass --n-particles', exit_code=2)
        n = int(ref)
    if n < 4:
        console.error(f'need at least 4 particles, got {n}', exit_code=2)

    volumes = read_strings(text, 'fnVolume')
    models = read_strings(text, 'fnModParticle')
    if len(volumes) != len(models):
        console.error(f'fnVolume ({len(volumes)}) and fnModParticle ({len(models)}) lengths differ', exit_code=2)

    work = prm.parent / f'{prm.stem}_halves'
    if split == 'by-tomogram':
        if particle_counts is not None:
            counts_by_name = _read_counts(particle_counts)
        else:
            counts_by_name = count_particles_by_tomogram(particles_star)
        missing = [Path(m).stem for m in models if Path(m).stem not in counts_by_name]
        if missing:
            console.error(f'no particle count for: {", ".join(missing)}', exit_code=2)
        per_tomo = [counts_by_name[Path(m).stem] for m in models]
        if sum(per_tomo) != n:
            console.error(f'counts sum to {sum(per_tomo)}, expected {n}; stopping', exit_code=2)
        pos_a, pos_b = _assign_tomograms(per_tomo)
        n_a = sum(per_tomo[i] for i in pos_a)
        n_b = n - n_a
        if abs(n_a - n_b) / n >= 0.10:
            console.warning(f'half sizes {n_a} and {n_b} differ by 10% or more')
        for label, pos in (('A', pos_a), ('B', pos_b)):
            console.info(f'half {label}:')
            for i in pos:
                console.info(f'  {per_tomo[i]:6d}  {Path(models[i]).name}')
        halves = [
            ('A', [volumes[i] for i in pos_a], [models[i] for i in pos_a], [], n_a),
            ('B', [volumes[i] for i in pos_b], [models[i] for i in pos_b], [], n_b),
        ]
    else:
        idx_a, idx_b = _split_indices(n, split, seed)
        halves = [
            ('A', volumes, models, idx_a, len(idx_a)),
            ('B', volumes, models, idx_b, len(idx_b)),
        ]
    console.info(f'split {split}: half A {halves[0][4]} particles, half B {halves[1][4]} particles')

    written = [
        _write_half(
            text=text, original=original, prm=prm, work=work, label=label,
            n_half=n_half, volumes=vols, models=mods, include=inc,
        )
        for label, vols, mods, inc, n_half in halves
    ]

    if print_only:
        for half_prm, _ in written:
            console.success(f'cd {half_prm.parent} && {peet_command.replace("{prm}", half_prm.name)}')
        return

    avg_a = _run_average(peet_command, written[0][0], written[0][1])
    avg_b = _run_average(peet_command, written[1][0], written[1][1])
    vol_a, vol_b = load_volume(avg_a), load_volume(avg_b)
    if vol_a.shape != vol_b.shape:
        console.error(f'half averages differ in shape: {vol_a.shape} vs {vol_b.shape}', exit_code=1)

    mask = spherical_mask(vol_a.shape, mask_radius, mask_edge)
    result = _analyse(vol_a, vol_b, mask=mask, voxel=voxel, n_rot=n_rotations, seed=seed)
    report = _write_report(result, work, (str(avg_a.relative_to(work)), str(avg_b.relative_to(work))))
    print(report.read_text())