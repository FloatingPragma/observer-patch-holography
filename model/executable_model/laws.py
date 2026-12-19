"""The law that ``python -m model`` runs: the Unison Spindle law in model/candidate_laws/unison_spindle, the reference
law of the Unison family of repair laws, with the Unison Loom law as its control."""
from __future__ import annotations

import importlib

NAME = 'unison_spindle'


def load(name: str = NAME):
    """The adapter that settles the stored runs of the Unison Spindle law again and checks them."""
    if name != NAME:
        raise SystemExit(f'unknown law {name!r}; the model runs {NAME}')
    return importlib.import_module('model.executable_model.spindle')
