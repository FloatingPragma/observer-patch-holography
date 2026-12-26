"""What a local two-stage reader can infer from a public frame and its tag."""

from collections import Counter
from itertools import product
import json
from pathlib import Path

import pytest

from ..janus import network
from . import menu, relation as rel, relation_trial as trial
from .exact import Q, ROOT


def test_questions_partition_native_turns():
    assert len(rel.FRAMES) == 15
    turns = [t for frame in rel.FRAMES for t in frame]
    assert len(turns) == len(set(turns)) == 60
    assert set(turns) == set(network.frames.turns)
    requests = [rel.code(f) for f in range(15)]
    for address in product(network.ports, (1, -1)):
        if address in requests:
            assert rel.index(address) == requests.index(address)
        else:
            with pytest.raises(ValueError):
                rel.index(address)


def test_weights_from_a_different_reader():
    # The switch extrapolates product replies. The reader counts fixed vertices.
    table = {}
    for turn in network.frames.turns:
        row = {}
        for f, frame in enumerate(rel.FRAMES):
            masses = rel.distribution(turn, f)
            assert masses == trial.relative(turn, f)
            assert sum(masses) == 1 and min(masses) >= 0
            for t, w in zip(frame, masses, strict=True):
                assert (w == 1) == (t == turn)
                row[t] = w
        assert Counter(row.values()) == {
            Q(1): 1, Q(): 15, Q(1)/4: 20, (3+ROOT)/8: 12, (3-ROOT)/8: 12,
        }
        table[turn] = row
    assert all(w == table[t][r] for r, row in table.items() for t, w in row.items())


def sharp(p, u):
    m = menu.sharp(u)
    return sum(network.side(p, w)*network.side(u, w)*prob
               for w, prob in zip(menu.AXES, m.masses, strict=True))


def test_later_signs_and_the_mixture():
    # Work with the service actually used at each end.
    ports = network.ports
    mean = {(p, u): sharp(p, u) for p, u in product(ports, repeat=2)}
    for (p, u), x in mean.items():
        assert x == menu.dot(p, u)
        assert sum(mean[q, u] for q in ports) == 0
        assert sum(mean[q, p]*mean[q, u] for q in ports) == 4*x
    # All rotations reduce to the identity after changing the second basis.
    profiles = set()
    for r in network.frames.turns:
        inv = tuple(r.index(u) for u in ports)
        profiles.add(tuple(mean[network.opp[inv[u]], v] for u, v in product(ports, repeat=2)))
        assert all(mean[inv[u], v] == mean[u, r[v]] for u, v in product(ports, repeat=2))
    assert len(profiles) == 60
    for u, v in product(ports, repeat=2):
        corr = sum(a*mean[network.opp[network.pole(u, a)], v] for a in (1, -1))/2
        mixture = sum(mean[network.opp[k], u]*mean[k, v] for k in ports)/12
        assert corr == -mean[u, v] == 3*mixture
    for p, q in product(ports, repeat=2):
        # The two isotropic averages give the product score without sign sampling.
        assert -mean[p, q]/9 <= Q(1)/9
        assert (-mean[p, q]/9 == Q(1)/9) == (q == network.opp[p])


@pytest.mark.parametrize("i", range(8))
def test_settled_episodes(i):
    data = json.loads(Path(__file__).with_name("relation.json").read_text(encoding="utf-8"))
    assert len(data) == 8
    row = trial.collect(i//4, bool(i % 2), bool(i & 2))
    assert data[i] == row
    if row["change"]:
        assert row["copy_excluded"] > 0
    elif not row["product"]:
        assert row["same"] == row["count"]
