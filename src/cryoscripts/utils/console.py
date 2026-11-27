'''
CRYOSCRIPTS: console output utilities
'''

# Import external dependencies
import sys
from collections.abc import Iterable, Iterator
from datetime import datetime
from pathlib import Path
from rich.console import Console
from rich.progress import (
    BarColumn,
    MofNCompleteColumn,
    Progress,
    TaskProgressColumn,
    TextColumn,
    TimeElapsedColumn,
    TimeRemainingColumn,
)
from rich.text import Text
from typing import TypeVar

# T: generic item type for track()
T = TypeVar('T')

# console: shared stderr console so output never pollutes piped stdout
console = Console(stderr=True, highlight=False)

# _script_name: name shown in the [bracket] prefix; defaults to the invoking script
_script_name: str = Path(sys.argv[0]).stem or 'cryoscripts'

# _LEVEL_STYLES: label and colour for each message level
_LEVEL_STYLES: dict[str, tuple[str, str]] = {
    'info': ('INFO:', 'bold cyan'),
    'success': ('SUCCESS:', 'bold green'),
    'warning': ('WARNING:', 'bold yellow'),
    'error': ('ERROR:', 'bold red'),
}

# set_script_name: override the name shown in the prefix (call once at script start)
def set_script_name(name: str) -> None:
    global _script_name
    _script_name = name

# info: print an informational message
def info(message: str) -> None:
    _emit('info', message)

# success: print a success message
def success(message: str) -> None:
    _emit('success', message)

# warning: print a warning message
def warning(message: str) -> None:
    _emit('warning', message)

# error: print an error message, optionally exiting with the given code
def error(message: str, *, exit_code: int | None = None) -> None:
    _emit('error', message)
    if exit_code is not None:
        raise SystemExit(exit_code)

# message: print a plain message with the standard prefix but no level label
def message(message: str) -> None:
    _emit(None, message)

# progress: build a Progress instance with the standard prefix, for multi-task use
def progress(*, transient: bool = False) -> Progress:
    return Progress(
        TextColumn(f'[bold white]\\[{_script_name}][/] {_timestamp()}'),
        TextColumn('{task.description}'),
        BarColumn(),
        MofNCompleteColumn(),
        TaskProgressColumn(),
        TimeElapsedColumn(),
        TimeRemainingColumn(),
        console=console,
        transient=transient,
    )

# track: iterate over a sequence while showing a single progress bar
def track(
    sequence: Iterable[T],
    description: str = '',
    *,
    total: int | None = None,
    transient: bool = False,
) -> Iterator[T]:
    if total is None and hasattr(sequence, '__len__'):
        total = len(sequence)  # type: ignore[arg-type]
    with progress(transient=transient) as bar:
        yield from bar.track(sequence, total=total, description=description)

# _timestamp: current wall-clock time for the prefix
def _timestamp() -> str:
    return datetime.now().strftime('%H:%M:%S')

# _emit: assemble and print '[script] time LABEL: message'
def _emit(level: str | None, message: str) -> None:
    line = Text()
    line.append(f'[{_script_name}]', style='bold white')
    line.append(f' {_timestamp()} ', style='dim')
    if level is not None:
        label, style = _LEVEL_STYLES[level]
        line.append(f'{label} ', style=style)
    line.append(message)
    console.print(line)
