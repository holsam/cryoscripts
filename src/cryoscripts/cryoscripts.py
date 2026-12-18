'''
cryoscripts: 'cryoscripts' command to display all available commands
'''

# Import external dependencies
from rich import box
from rich.console import Console
from rich.table import Table

# Import internal cryoscripts objects
from cryoscripts.utils.cli import cryoscriptsCommand

# AVAILABLE_COMMANDS
AVAILABLE_COMMANDS = {
    'min_proj': {
        'entrypoint': 'min_proj',
        'description': 'Create a minimum projection TIFF from a RELION 5 extracted 2D particle stack.',
    },
    'setup_peet': {
        'entrypoint': 'setup_peet',
        'description': 'Write a PEET project (.epe + .prm) for generating an initial subvolume average.',
    },
    'relion2mod': {
        'entrypoint': 'relion2mod',
        'description': 'Convert RELION 5 subtomogram/particle coordinates to IMOD point models.',
    },
    'peet_half_agreement': {
        'entrypoint': 'peet_half_agreement',
        'description': 'Split a PEET .prm into two halves and test whether their averages agree beyond radial symmetry.',
    },
}

# Initialise Typer class for cryoscripts command
cryoscripts_app = cryoscriptsCommand('cryoscripts', no_args_is_help=False)

@cryoscripts_app.command()
def main():
    '''
    Miscellaneous scripts & resources for cryoEM work
    '''
    table = Table(
        title='cryoscripts 🧊',
        box=box.ROUNDED,
        leading=1,
        title_style='bold italic',
    )
    table.add_column('CLI command', style="cyan", no_wrap=True)
    table.add_column('Description')
    for key, value in AVAILABLE_COMMANDS.items(): 
        table.add_row(value['entrypoint'], value['description'])
    console = Console()
    console.print('\n',table,'\n')

# Add console entrypoint
if __name__ == "__main__":
    cryoscripts_app()