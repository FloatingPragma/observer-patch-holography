"""The law that ``python -m model`` runs: the Unison Spindle law in model/candidate_laws/unison_spindle, the reference
law of the Unison family of repair laws, with the Unison Loom law as its control."""
from __future__ import annotations

import importlib
from pathlib import Path

NAME = 'unison_spindle'


def names():
    """List the reference adapter and packages that expose candidate.py."""
    root = Path(__file__).resolve().parents[1] / 'candidate_laws'
    return sorted({NAME} | {p.parent.name for p in root.glob('*/candidate.py')})


def load(name: str = NAME):
    """The adapter that settles the stored runs of the Unison Spindle law again and checks them."""
    if name == NAME:
        return importlib.import_module('model.executable_model.spindle')
    if name == 'n4_register':
        name = 'mamenas_visser'
    # Retain explicit replay requests without adding archived laws to discovery.
    archived = Path(__file__).resolve().parents[1] / 'archived_laws'
    if name not in names() and not (
        name.isidentifier() and (archived / name / 'candidate.py').is_file()
    ):
        raise SystemExit(f'unknown law {name!r}; the model runs {NAME}')
    return importlib.import_module(f'model.candidate_laws.{name}.candidate')
