"""The executable law of the model: the reciprocal seam law in model/candidate_laws/reciprocal_seam_v5."""
from __future__ import annotations

import importlib

NAME = 'reciprocal_seam_v5'


def load(name: str = NAME):
    """The candidate.py module of the reciprocal seam law."""
    if name != NAME:
        raise SystemExit(f'unknown law {name!r}; the model runs {NAME}')
    return importlib.import_module(f'model.candidate_laws.{NAME}.candidate')
