"""Three nested remote signal menus on the retained contact experiment."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

from sympy import Matrix, zeros

from model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.survey.inputs import (
    read as pilots,
)
from .. import read as v

HERE = Path(__file__).resolve().parent
BASE = 1360240000
B_PATH = (1223, 1222, 1228, 1231, 1229, 1221, 1223)


def second_sender(p):
    """Use the stocks already installed for the 77341 sender."""
    edges = [tuple(t[:4:3]) for t in p["taps"]]
    row = [BASE + x for x in B_PATH]
    assert all(set(row).isdisjoint(c) for c in v.held.r.MATCHED)
    start = {
        k: 5 if k == BASE + 1221 else 1 if k - BASE in (1223, 1229) else 4 for k in row
    }
    path = list(zip(row, row[1:]))
    route = path + path[-2:0:-1]
    assert len(route) == 10
    j = p["ids"].index(77342)
    column = [
        int(b == j) - int(a == j) for a, b in zip(p["left"], p["right"], strict=True)
    ]
    assert sum(c * c for c in column) == 6
    for sign in (1, -1):
        stocks = start.copy()
        labels = {k: k for k in row}
        pulse = [0] * len(edges)
        for a, b in route[::sign]:
            swap = pilots.hand.s.swap_term(stocks[a], stocks[b])
            stocks[a], stocks[b] = swap.left, swap.right
            labels[a], labels[b] = labels[b], labels[a]
            if (a, b) in edges:
                pulse[edges.index((a, b))] += swap.flux
            else:
                pulse[edges.index((b, a))] -= swap.flux
        assert stocks == start and all(k == x for k, x in labels.items())
        assert pulse == [sign * c for c in column]
    return column


def arrivals(p):
    patch, A, _, _ = v.joint.channel.launch()
    assert patch == p
    B = second_sender(p)
    assert p["ids"][:4] == [77348, 77458, 77339, 77352]
    C = Matrix(pilots.hand.s.bridge.paths.r.incidence(p).tolist())
    assert all(
        A[i] == B[i] == 0 for i in range(C.rows) if any(C[i, j] for j in (0, 1, 3))
    )
    # The reverse impulse from each receiver needs only known columns for
    # two steps. Tap 4 also permits three. Symmetry recovers each gain.
    missing = [i for i, b in enumerate(p["right"]) if b < 0]
    assert missing and min(p["left"]) >= 0
    assert all(
        min(a, b) >= 0
        for a, b in zip(p["left"], p["right"], strict=True)
        if a in (0, 1, 2, 3) or b in (0, 1, 2, 3)
    )

    def gain(tap, count, word):
        history = list(pilots.hand.trace(p, pilots.impulse(p, tap), steps=count + 1))
        assert all(not e[i] for e in history[:-1] for i in missing)
        return sum(k * y for k, y in zip(history[-1], word, strict=True))

    def vector(n, word):
        out = Matrix([gain(j, n, word) for j in (4, 10, 23)])
        assert not (pilots.R * out)[0]
        return out

    first, second = vector(1, A), vector(2, A)
    held = vector(2, B)
    plane = Matrix.hstack(first, second)
    assert plane.rank() == 2
    assert plane == (v.X * pilots.columns(p, A))[:, :2]
    assert vector(1, B) == first
    assert held == second + Q(2, 27) * first
    assert first[0] == 0 and second[0] == -Q(1, 1539)
    stretch = Q(gain(4, 3, B) / second[0])
    assert stretch == Q(508, 171)
    # The last unknown coordinate drops out of det(first, arrival).
    assert (pilots.R * (v.X * pilots.columns(p, A))[:, 2])[0] == -Q(1, 9)
    return dict(
        extra_face=77342,
        route=list(B_PATH),
        first=list(map(str, first)),
        second=list(map(str, second)),
        held_second=list(map(str, held)),
        third_projection=str(stretch),
        hull_ratio_middle="28/27",
        hull_ratio_outer_at_least=str(stretch),
    )


def reading(p, x, alt, u, vectors):
    # Alpha interpolates the two receiver offsets and extrapolates to the
    # other endpoint. J(g),J(h) in limits() concern the listed vectors,
    # with a perturbation estimate uniform in all three starting means.
    far = 2 * x - alt
    assert far[2, 2] == Q(30, 204)
    bounds = v.limits(p, far, alt, u, vectors)
    assert bounds[:2] == [["11/1000", "2/125"], ["33/1000", "21/500"]]
    g, h, _ = vectors
    assert h == pilots.ELL and x - alt == h * Matrix([[0, 0, 1]])
    assert (pilots.R * g)[0] == -Q(1, 6) and (pilots.R * h)[0] == Q(3, 2)
    assert (pilots.R * u)[0] == Q(1, 4)
    assert v.Z * h == zeros(1, 1)
    assert Q(11, 42) > Q(1, 4) and Q(16, 33) < Q(1, 2)
    h0, h1 = v.joint.interval(v.joint.moments(p))[0]["h"]
    assert 8 < h0 < h1 + 3 * Q(15, 1000) < Q(81, 10)
    small = (Q(1, 6) + Q(3, 8)) / (4 * Q(81, 10))
    large = (Q(1, 6) + Q(3, 4)) / 32
    assert Q(1, 60) < small < large < Q(3, 100)
    return dict(
        signal_normal=[1, -1, -1],
        local_normal_response="-1/9",
        normal_variance_open=["8", "81/10"],
        count_area_loss_open=["1/60", "3/100"],
    )


def transfer(p):
    # Two opposite directions and a local calibration per signed write.
    # Pair both quadratures by preparation, without mixing instrument signs.
    report = json.loads((pilots.hand.HERE / "readings.json").read_bytes())
    assert report["manifest_sha256"] == v.joint.p.send.m.PIN
    hits = []
    for source, dest in [(0, 7), (7, 0)]:
        e = pilots.impulse(p, source)
        history = list(pilots.hand.trace(p, e))
        assert history[0][dest] == 0
        hits.append([-sum(t[dest] for t in history[:n]) / 54 for n in (1, 2, 3)])
    assert hits[0] == hits[1] == [0, Q(1, 9234), Q(8, 29241)]
    for arm in report["setups"]:
        a, b = arm["writes"]
        assert [Q(t) for t in arm["remote"]] == [a * b * t for t in hits[0]]
        assert [Q(t) for t in arm["local"]] == [-Q(a, 54), -Q(b, 54)]
    return dict(
        taps=[0, 7],
        per_signed_write_pair=list(map(str, hits[0])),
        normalized_gain_change="0",
    )


def compare():
    # The middle normalized footprint has area (2 + 2/27), compared to 2.
    x2, y2 = Q(28, 27), Q(508, 171)
    assert (2 + Q(2, 27)) / 2 == x2
    assert Q(1018, 1000) ** 2 < x2 < Q(1019, 1000) ** 2
    assert Q(1723, 1000) ** 2 < y2
    assert Q(2101, 1515) > Q(138, 100) > Q(115, 85)
    return dict(
        inner_secant_below="1515/1000",
        outer_secant_above="2101/1000",
        ratio_above="138/100",
        common_fit_relative_error_above="15/100",
    )


def run(full=False):
    raw = (v.HERE / "readings.json").read_bytes()
    parent = v.run(full)
    assert json.loads(raw) == parent
    receipt = (pilots.HERE / "readings.json").read_bytes()
    assert json.loads(receipt) == pilots.run()
    p, x, alt, u, vectors = v.centres()
    return dict(
        release=parent["release"],
        run=parent["run"],
        manifest_sha256=parent["manifest_sha256"],
        volume_sha256=sha256(raw).hexdigest(),
        pilot_sha256=sha256(receipt).hexdigest(),
        menus=arrivals(p),
        reciprocal_clock=transfer(p),
        slopes=reading(p, x, alt, u, vectors),
        geometric_test=compare(),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--full", action="store_true")
    args = parser.parse_args()
    result = run(args.full)
    if args.verify:
        assert result == json.loads((HERE / "readings.json").read_text())
        print("Verified two remote writers and both annular comparisons.")
    else:
        print(json.dumps(result, indent=2))
