"""The executable model: everything that is fixed for every candidate law.

The carrier is the spherical echosahedral federation. One cell, the echosahedron, has 12 ports, 30 seams and
20 faces with the incidence and the sixty rotations of the icosahedron. The federations of 20, 80 and 320 cells
glue complete cells by external seams. A candidate law lives in ``model/candidate_laws/<name>`` and declares a
generator or a local seam channel on this carrier, its parameter provenance and its evidence for the finite
theorem premises. ``python -m model`` replays level-indexed repair on the Level 0 and Level 1 spheres and
compares the results with the released records (``reference.py``).
"""
from . import carrier
from .carrier import CELL_SEAMS, EMITTER_SEAM, NAMES, Carrier, cell, federation
from .symmetry import incident, rotations

__all__ = ['CELL_SEAMS', 'EMITTER_SEAM', 'NAMES', 'Carrier', 'carrier', 'cell', 'federation', 'incident', 'rotations']
