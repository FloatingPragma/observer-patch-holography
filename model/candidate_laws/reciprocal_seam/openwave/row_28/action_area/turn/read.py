"""Compare actions on a turn and its two separate legs at adjacent owners."""

import argparse
from fractions import Fraction as Q
from itertools import combinations
import json
from math import isqrt
from pathlib import Path

from ..patch import read as patch

HERE = Path(__file__).resolve().parent


def cross(first, second, turn):
    """Bilinear entry at the centre. External endpoint costs cancel."""
    return (first + second - turn) / 2


def control(b):
    """Gram entries multiplied by sqrt(3), for the equilateral controls."""
    b = Q(b)
    if b < 0:
        raise ValueError("negative added energy")
    # Start with the affine field, then add a common interior circulation.
    common = (1 + b) / 12
    diag = Q(1, 3) + common
    off = -Q(1, 6) + common
    direct = 2 * diag
    turned = 2 * direct - 2 * off
    assert cross(direct, direct, turned) == off
    return dict(
        added_over_affine_variance=str(b),
        diagonal=str(diag),
        cross=str(off),
        turn_over_direct=str(turned / direct),
    )


def record(mounted=None):
    graph, rows, cols, counts, manifests = patch.act.geometry(mounted)
    patch.act.certify(rows, cols, counts, [1, 2, 5, 15, 16])
    hub = sorted(patch.layout(graph, cols)[2])
    assert hub == [1597150344, 1597150392]
    _, stations, _ = patch.layout(graph, cols)
    near = sorted(set().union(*(set(graph[v]) for v in hub)) - set(hub))
    far = sorted(set(stations) - set(hub) - set(near))
    assert len(near) == len(far) == 4
    types = {v: i for i, group in enumerate((hub, near, far)) for v in group}
    for v in stations:
        assert (
            sorted(types.get(nb, 3) for nb in graph[v])
            == ([0, 1, 1], [0, 2, 3], [1, 2, 3])[types[v]]
        )
    legs = sorted({tuple(sorted((v, u))) for v in stations for u in graph[v]})
    assert len(legs) == 19
    readings = [patch.trial(graph, list(e)) for e in legs]

    def cost(row):
        return -sum(map(Q, row["phases"]))

    single = {e: cost(t) for e, t in zip(legs, readings, strict=True)}
    turns = []
    magnetic = {}
    for v in stations:
        for i, j in combinations(sorted(graph[v]), 2):
            path = [i, v, j]
            row = patch.trial(graph, path)
            a, b = [single[tuple(sorted((v, k)))] for k in (i, j)]
            row["cross"] = str(cross(a, b, cost(row)))
            turns.append(row)
            if v != hub[0]:
                continue
            if all(k not in hub for k in (i, j)):
                continue
            _, r = patch.act.trial(path, graph, cols, counts)
            assert r["face"] in (15, 16) and r["phase"] == row["phases"][0]
            magnetic[str(r["face"])] = r
    assert len(turns) == 30 and {t["cross"] for t in turns} == {"0"}
    assert set(single.values()) == {Q(1, 54)}
    assert {k: r["magnetic_hessian"] for k, r in magnetic.items()} == {
        "15": "6",
        "16": "6",
    }
    area = Q(isqrt(27 * 10**16), 2 * 10**8)
    assert area**2 < Q(27, 4) < (area + Q(1, 10**8)) ** 2
    tick_limit = Q(792315, 10**6)
    assert tick_limit**2 * area > Q("1.6309682414")
    return dict(
        release="20261203-electric-seams-v1",
        manifests=manifests,
        survey_sha256=patch.act.survey.digest(patch.act.survey.HERE / "ports.json"),
        reference=patch.act.HOME,
        centres=hub,
        near=near,
        far=far,
        direct=readings,
        turns=turns,
        paired_magnetic=magnetic,
        controls=[control(0), control(1)],
        bessel_strict_floor="9/4",
        uniform_through_floor_lower=str(area),
        tick_ceiling_upper=str(tick_limit),
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--mounted", type=Path)
    print(json.dumps(record(ap.parse_args().mounted), indent=2))
