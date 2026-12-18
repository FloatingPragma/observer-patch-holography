"""The law that ``python -m model`` runs: the Unison Arc law in model/candidate_laws/unison/round_screen, the reference
member of the Unison family of repair laws."""
from __future__ import annotations

import importlib

NAME = 'unison_arc'


def load(name: str = NAME):
    """The adapter that settles the reference runs of the Unison Arc law again and checks them."""
    if name != NAME:
        raise SystemExit(f'unknown law {name!r}; the model runs {NAME}')
    return importlib.import_module('model.executable_model.arc')
