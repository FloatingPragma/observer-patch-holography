"""Cross-check the probability proof without sampling an observer."""

from collections import defaultdict
from dataclasses import replace
from itertools import product
import json
from pathlib import Path

import pytest

from ..janus import law as janus, network
from . import audit, echo, menu, proof
from .exact import Q, ROOT, choose, cuts

AXES = menu.AXES
PORTS = network.ports


def test_frame_and_worst_switch_load():
    assert AXES == (0, 1, 4, 5, 8, 9)
    for p, q in product(AXES, repeat=2):
        assert sum(menu.dot(p, r) * menu.dot(r, q) for r in AXES) == 2 * menu.dot(p, q)

    def square(signs):
        return sum(
            x * y * menu.dot(p, q)
            for p, x in zip(AXES, signs, strict=True)
            for q, y in zip(AXES, signs, strict=True)
        )

    assert max(map(square, product((-1, 1), repeat=6))) == menu.H * menu.H


def test_original_two_sign_report_by_direct_pole_sum():
    for q, p in product(PORTS, repeat=2):
        direct = defaultdict(Q)
        for u in PORTS:
            x, y = network.side(p, u), network.side(q, u)
            direct[((q, x * y), x)] += Q(*janus.weight(q, u)) / 40
        assert proof.events(menu.sharp(q), p) == direct


def test_joint_marginals_leak_and_negative_controls():
    proof_row = proof.certificate()
    assert proof_row == json.loads(
        Path(__file__).with_name("proof.json").read_text(encoding="utf-8")
    )
    assert proof_row["match"] == [[5, 1, 16], [1, 0, 4], [7, -1, 16]]
    assert [r[1] for r in proof_row["leaked"]] == [[0, 0, 1], [3, -1, 32]]
    assert echo.failures() == {
        "even": [[0], 1, [2, 0, 1]],
        "sign": [[1], 8, [5, 1, 5]],
        "transverse": [[0], 1, [15, 3, 20]],
    }
    with pytest.raises(ValueError, match="turned"):
        menu.compile_menu(proof.extreme())


def test_unread_comparison_is_the_average_for_all_six_settings():
    m = echo.setting(echo.WORD)
    tables = [proof.probabilities(m, p) for p in PORTS]
    for i in AXES:
        changed = echo.change(m.outlets, i)
        assert echo.change(changed, i) == m.outlets
        other = menu.compile_menu(iter(changed))
        new = [proof.probabilities(other, p) for p in PORTS]
        for old, seen in zip(
            zip(*tables, strict=True), zip(*new, strict=True), strict=True
        ):
            assert echo.transform(old, i) == seen
            through = []
            for p in PORTS:
                a, b = proof.probabilities(menu.sharp(i), p)
                through.append(a * old[i] + b * old[network.opp[i]])
            assert all(
                x + y == 2 * z for x, y, z in zip(old, seen, through, strict=True)
            )


def test_unbalanced_or_malformed_requests():
    a, b = menu.sharp(0).outlets
    for rows in [
        (a, a),
        (a,),
        (a, replace(b, tag=(0, 0))),
        (a, replace(b, flow=a.flow)),
        (a, replace(b, flow=b.flow[1:])),
        (a, replace(b, flow=(Q(1) / 4,) + (Q(),) * 5)),
    ]:
        with pytest.raises(ValueError):
            menu.compile_menu(rows)
    with pytest.raises(TypeError):
        menu.sharp_outlet(0, 0.5)
    with pytest.raises(ValueError):
        menu.sharp(0).draw(iter([0, -1, 2, 3]))


def test_refinement_on_both_sides_of_a_cut():
    size = 1 << 64
    for first in [Q(1) / 2, ROOT / 5, 1 - ROOT / 5]:
        w = (Q(), first, Q(), 1 - first)
        edge, interior = cuts(w, size)[1]
        assert choose(w, [edge - 1]) == 1
        assert choose(w, [edge + 1]) == 3
        assert audit.compare(edge, size, first.coefficients()) == -int(interior)
        if interior:
            with pytest.raises(ValueError, match="longer"):
                choose(w, [edge])
            assert choose(w, [edge, 0]) == 1
            assert choose(w, [edge, size - 1]) == 3
        else:
            assert choose(w, [edge]) == 3
    for bad in [(Q(-1), Q(2)), (Q(1) / 2,)]:
        with pytest.raises(ValueError):
            choose(bad, [0])
