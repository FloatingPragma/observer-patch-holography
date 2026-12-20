"""Replay the Spindle reference, run a candidate, or inspect the carrier.

    python -m model                 replay eight reference runs
    python -m model --full          include the confirmation cohort
    python -m model --arrays        also compare platform-dependent array bytes
    python -m model run --list      show candidates with a small-sphere runner
    python -m model run --help      run a named law or trusted Python file
    python -m model carrier         check the fixed carrier
    python -m model cosmology       print the separate Level 202 calculation
"""
from __future__ import annotations

import json
import sys

COMMANDS = ('carrier', 'cosmology', 'run')


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    command, rest = (argv[0], argv[1:]) if argv[:1] and argv[0] in COMMANDS else (None, argv)
    if command is None:
        if rest[:1] in (['-h'], ['--help']):
            print(__doc__)
        from .executable_model import laws
        return laws.load().run(rest)
    if command == 'run':
        from .executable_model import experiment
        return experiment.run(rest)
    if rest:
        raise SystemExit(f'usage: python -m model {command}')
    if command == 'cosmology':
        from .cosmology import postdictions
        print(json.dumps(postdictions(), indent=2, default=str))
        return 0
    from .executable_model import carrier, validation
    try:
        result = validation.run(levels=(0, 1, 2))
    except ValueError as exc:
        print(json.dumps({'checks': {}, 'problems': [str(exc)]}, indent=1))
        return 1
    problems = carrier.check(result)
    summary = {key: {k: v for k, v in entry.items() if not isinstance(v, (list, dict)) or k == 'degrees'}
               for key, entry in result.items()}
    print(json.dumps({'checks': summary, 'problems': problems}, indent=1))
    return 1 if problems else 0


if __name__ == '__main__':
    code = main()
    sys.exit(code if isinstance(code, int) else 0)
