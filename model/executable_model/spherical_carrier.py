"""Exact inventory of a uniform fourfold refinement of the echosahedral carrier."""

from dataclasses import dataclass


COSMOLOGICAL_LEVEL = 202


@dataclass(frozen=True)
class SphericalCarrier:
    """One echosahedron belongs to each triangle of the subdivided sphere."""

    level: int

    def __post_init__(self):
        if type(self.level) is not int or self.level < 0:
            raise ValueError("subdivision level must be a nonnegative integer")

    @property
    def cells(self) -> int:
        return 20 * 4**self.level

    def census(self) -> dict[str, int]:
        cells = self.cells
        return {
            "cells": cells,
            "ports": 12 * cells,
            "internal_seams": 30 * cells,
            "shared_gateways": 3 * cells // 2,
            "triangulation_vertices": cells // 2 + 2,
            "base_edge_links": 2**self.level,
        }


COSMOLOGICAL_CARRIER = SphericalCarrier(COSMOLOGICAL_LEVEL)
