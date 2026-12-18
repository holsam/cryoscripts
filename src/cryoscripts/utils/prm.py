'''
cryoscripts: PEET .prm parsing and MATLAB literal utilities
'''

# Import external dependencies
import re

# find_assignment: span of the 'key = value;' statement in prm text, None if absent
def find_assignment(text: str, key: str) -> tuple[int, int] | None:
    match = re.search(rf'^[ \t]*{re.escape(key)}[ \t]*=', text, flags=re.MULTILINE)
    if match is None:
        return None
    depth, quoted, i = 0, False, match.end()
    while i < len(text):
        char = text[i]
        if quoted:
            quoted = char != "'"
        elif char == "'":
            quoted = True
        elif char == '#':
            # comment runs to end of line; skip it
            i = text.find('\n', i)
            if i == -1:
                return match.start(), len(text)
            continue
        elif char in '[{(':
            depth += 1
        elif char in ']})':
            depth -= 1
        elif char == ';' and depth == 0:
            return match.start(), i + 1
        elif char == '\n' and depth == 0:
            # statement without a semicolon
            return match.start(), i
        i += 1
    return match.start(), len(text)


# read_value: raw right-hand side of an assignment, None if the key is absent
def read_value(text: str, key: str) -> str | None:
    span = find_assignment(text, key)
    if span is None:
        return None
    statement = text[span[0] : span[1]]
    return statement.split('=', 1)[1].strip().rstrip(';').strip()


# set_assignment: replace or append one assignment, leaving every other line byte-for-byte unchanged
def set_assignment(text: str, key: str, value: str) -> str:
    statement = f'{key} = {value};'
    span = find_assignment(text, key)
    if span is None:
        return text.rstrip('\n') + '\n' + statement + '\n'
    return text[: span[0]] + statement + text[span[1] :]


# read_strings: quoted strings in a cell-array assignment, in file order
def read_strings(text: str, key: str) -> list[str]:
    return re.findall(r"'([^']*)'", read_value(text, key) or '')


# matlab_vector: MATLAB row vector literal for a list of ints
def matlab_vector(values: list[int]) -> str:
    return '[' + ' '.join(str(v) for v in values) + ']'


# matlab_cell: MATLAB cell array literal of quoted strings, joined by separator (default one per line)
def matlab_cell(items: list[str], *, separator: str = ',\n') -> str:
    return '{' + separator.join(f"'{item}'" for item in items) + '}'
