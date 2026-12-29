"""Load the level-indexed repair replay or an explicitly named archived law."""
from __future__ import annotations

import importlib
from pathlib import Path

NAME = 'level_indexed_repair'


def names():
    """List the reference replay and current packages that expose candidate.py."""
    root = Path(__file__).resolve().parents[1] / 'candidate_laws'
    return sorted({NAME} | {p.parent.name for p in root.glob('*/candidate.py')})


def load(name: str = NAME):
    """The adapter that settles the stored runs of the reference repair law again and checks them."""
    if name == NAME:
        return importlib.import_module('model.executable_model.reference')
    if name == 'janus':  # archived; replayed only on request
        return importlib.import_module('model.candidate_laws.janus.replay')
    if name == 'n4_register':
        name = 'mamenas_visser'
    # Retain explicit replay requests without adding archived laws to discovery.
    archived = Path(__file__).resolve().parents[1] / 'archived_laws'
    if name not in names() and not (
        name.isidentifier() and (archived / name / 'candidate.py').is_file()
    ):
        raise SystemExit(f'unknown law {name!r}; the model runs {NAME}')
    return importlib.import_module(f'model.candidate_laws.{name}.candidate')
