"""Replay the Unison Arc law, check the fixed carrier or print the level 202 cosmology.

The Unison family of repair laws is the leading candidate family, and the Unison Arc law is its reference member. In
these laws observers reconstruct a quantum field from their own records, and a reconstruction of de Sitter space with
gravity has been shown only conditionally. Other laws are under investigation, and the final law, the one that unifies
the theory and discharges all premises, has not been found.

    python -m model            # settle the reference runs of Levels 0 to 2 again and compare them with the records
    python -m model --full     # the three Level 3 runs as well
    python -m model carrier    # the checks of the fixed carrier
    python -m model cosmology  # the level 202 sphere read as the observers' horizon
"""
from __future__ import annotations

import json
import sys

COMMANDS = ('carrier', 'cosmology')


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    command, rest = (argv[0], argv[1:]) if argv[:1] and argv[0] in COMMANDS else (None, argv)
    if command is None:
        if rest[:1] in (['-h'], ['--help']):
            print(__doc__)
        from .executable_model import laws
        return laws.load().run(rest)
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
