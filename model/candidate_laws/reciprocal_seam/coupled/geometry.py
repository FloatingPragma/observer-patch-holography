"""Shared native port wiring and the geometry needed to check the pilot."""

import json
from pathlib import Path

import numpy as np

from model.executable_model.carrier import federation
from model.experiments.mamenas_visser_formation.geometry import neighbors


GEOMETRY_FILES = ("neighbors.u32", "reverse.u8", "ports.u8", "colors.u8")


def pilot_geometry():
    """Read the native wiring without loading any retired observer records."""
    return json.loads(Path(__file__).with_name("pilot-geometry.json").read_text())


def topology(level, root):
    """Use the deposited carrier and the release's native slot/colour convention."""
    board = federation(level)
    root_neighbors = np.array([row["neighbors"] for row in root], dtype=np.int32)
    root_back = np.array([row["reciprocal_slots"] for row in root], dtype=np.uint8)
    root_colors = [row["colors"] for row in root]
    adjacent, back = neighbors((root_neighbors, root_back), level, 0, board.cells)
    ends = {}
    for a, b in board.external:
        i, p = divmod(a, 12)
        j, q = divmod(b, 12)
        ends[i, j], ends[j, i] = p, q
    if len(ends) != 3 * board.cells:
        raise ValueError("Expected three distinct gateway neighbours per owner")
    ports = np.empty((board.cells, 3), dtype=np.uint8)
    colors = np.empty_like(ports)
    for owner, peers in enumerate(adjacent):
        parent, shift = owner, 0
        for _ in range(level):
            parent, child = divmod(parent, 4)
            # Corner children rotate by their index. The centre rotates by two.
            shift += min(2, child)
        for slot, other in enumerate(peers):
            ports[owner, slot] = ends[owner, int(other)]
            colors[owner, slot] = root_colors[parent][(slot + shift) % 3]
    return adjacent.astype("<u4"), back, ports, colors
