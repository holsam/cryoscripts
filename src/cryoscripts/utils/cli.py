'''
cryoscripts: shared Typer class definition for commands
'''

# Import external dependencies
import typer
from typing import Any

# cryoscriptsCommand: Typer app with cryoscripts defaults (no completion, -h/--help)
class cryoscriptsCommand(typer.Typer):
    # __init__: set the command name and defaults with other Typer options passing through
    def __init__(self, name: str, **kwargs: Any) -> None:
        kwargs.setdefault('add_completion', False)
        kwargs.setdefault('no_args_is_help', True)
        kwargs.setdefault('context_settings', {'help_option_names': ['-h', '--help']})
        super().__init__(name=name, **kwargs)
