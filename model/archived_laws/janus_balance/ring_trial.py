"""Ordinary signs update one conditional generator on a shared contact."""

import json

from .contact_trial import collect


BLOCKS = ((0, 1, False), (0, 2, False), (1, 1, False), (1, 2, False),
          (1, 4, False), (1, 2, True))


if __name__ == "__main__":
    print(json.dumps([collect(level, "single", samples=n, fixed=fixed)
                      for level, n, fixed in BLOCKS], indent=2))
