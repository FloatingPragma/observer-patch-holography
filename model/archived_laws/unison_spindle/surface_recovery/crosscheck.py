"""Cross-check the map counts using the unblinded coarse triangles and their subdivisions."""

import argparse
import json
from pathlib import Path

import networkx as nx
import numpy as np

from ...chime import sphere
from ...unison_loom import reader
from ..registration import split
from . import common


def maps():
    """Enumerate symmetries of the original twelve corners, then lift them twice."""
    coarse = nx.Graph()
    for triangle in sphere.sphere(0).tolist():
        nx.add_cycle(coarse, triangle)
    group = np.array([[g[k] for k in range(12)]
                      for g in nx.isomorphism.GraphMatcher(coarse, coarse).isomorphisms_iter()])
    for level in range(2):
        mesh = nx.Graph()
        for triangle in sphere.sphere(level).tolist():
            nx.add_cycle(mesh, triangle)
        edges = sorted(tuple(sorted(pair)) for pair in mesh.edges())
        numbers = {e: len(mesh)+j for j, e in enumerate(edges)}
        mids = [[numbers[tuple(sorted(pair))] for pair in g[edges]] for g in group]
        group = np.column_stack((group, mids))
    faces = sphere.sphere(2)
    index = {tuple(sorted(face)): j for j, face in enumerate(faces)}
    homes = np.array([[index[tuple(sorted(t))] for t in g[faces]] for g in group])
    return homes


def arrangements(info):
    grid = reader.layout(info)
    e = np.zeros((320, 320), int)
    i, j = grid.pair.T
    e[i, j] = e[j, i] = 1+grid.port
    group = maps()
    pulse = group[(e[group[:, i], group[:, j]] == e[i, j]).all(axis=1)]
    both = pulse[((pulse-np.arange(320)) % 2 == 0).all(axis=1)]
    return dict(surface=group, free_basis=pulse, retained=both)


def audit(root, receipt):
    by_name = {'spindle': [], 'loom': [], 'changes': []}
    deliveries = split.deliveries(root, keys=common.KEYS, manifests=common.MANIFESTS)
    for _, info, _, first, second in deliveries:
        by_name['spindle'].append(first)
        by_name['loom'].append(second)
        code = sphere._codes(info).astype(int).reshape(320, -1, 3)
        by_name['changes'].append((code//3 % 3-code//27).transpose(1, 0, 2))
    groups = arrangements(info)
    if {k: len(v) for k, v in groups.items()} != dict(surface=120, free_basis=4, retained=2):
        raise ValueError('unexpected symmetry count')
    for name, readings in by_name.items():
        for rule, group in groups.items():
            first_difference = []
            for v in readings:
                # The identity agrees throughout. For each other image find
                # its first mismatch, or mark its tie beyond the end.
                gap = v[:, group] != v[:, None]
                if gap.ndim == 4:
                    gap = gap.any(axis=-1)
                when = np.where(gap.any(axis=0), gap.argmax(axis=0)+1, np.inf)
                first_difference.append(np.partition(when, -2, axis=0)[-2])
            for limit in (1, 2, 4, 8, 'full'):
                when = np.array(first_difference)
                done = np.isfinite(when) if limit == 'full' else when <= limit
                unique = done.sum(axis=1)
                wanted = receipt['tests'][name][rule]['shared'][str(limit)]
                if wanted != dict(unique=unique.sum(), fewest=unique.min(), most=unique.max()):
                    raise ValueError((name, rule, limit))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    receipt = json.loads(Path(__file__).with_name('results.json').read_bytes())['common']
    audit(parser.parse_args().root, receipt)
