"""Closed rim and reversed partial launches in the charged Level 202 aperture."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from .. import read as pair

HERE = Path(__file__).resolve().parent
H = pair.echo.H
LISTEN = (23, 37)
# The two directed paths on each ring exchange the same labels and restore them.
RIMS = (((3,), (5, 4, 1, 2, 0)), ((7, 10, 11, 9), (6, 8)))


def transpose(path):
    return path + path[:-1][::-1]


FIRST, SECOND = (transpose(x) + transpose(y) for x, y in RIMS)


def verify_chart(p, internal):
    """Check the orientations and the two-step dependence region."""
    assert p["ids"][:4] == [77348, 77458, 77339, 77352]
    assert p["corners"][:4] == [6, 6, 114, 6]
    sides = list(zip(p["left"], p["right"], strict=True))
    assert (sides[23], sides[37], sides[39]) == ((2, 3), (2, 5), (2, 3))
    assert internal == [*range(12), 39]
    owners = []
    for j, (left, right) in enumerate(RIMS):
        path = left + right
        assert set(path) == set(range(6 * j, 6 * j + 6))
        starts = [p["taps"][i][0] for i in path]
        assert len(set(starts)) == 6
        assert starts[1:] + starts[:1] == [p["taps"][i][3] for i in path]
        owners.append(set(starts))
        assert sorted(sides[i] for i in path) == [(j, 2)] * 5 + [(j, 3)]
    assert owners[0].isdisjoint(owners[1])
    assert all(sum(p["taps"][39][k] in group for k in (0, 3)) == 1 for group in owners)
    assert all(g >= 0 for f, g in sides if f <= 3)
    assert {
        i for i, (f, g) in enumerate(sides) if min(f, g) >= 0 and min(f, g) <= 1
    } == set(range(12))


def exchange(p, word, labels, e):
    for i in word:
        x, _, _, y = p["taps"][i][:4]
        term = pair.echo.swap_term(labels[x], labels[y], e[i])
        labels[x], labels[y], e[i] = term.left, term.right, F(term.flux)


def outward(p, e):
    result = {}
    for i, value in enumerate(e):
        x, _, _, y = p["taps"][i][:4]
        if value:
            result[x] = result.get(x, 0) + value
            result[y] = result.get(y, 0) - value
    return {str(k): str(v) for k, v in sorted(result.items()) if v}


def detect(e):
    return [str(e[i]) for i in LISTEN]


def pilot(p, before, start=(), finish=()):
    """One preparatory wait, parked release word, one subsequent free comparison."""
    labels = before.copy()
    e = [F(0)] * len(p["taps"])
    flux = [F(0)] * len(p["ids"])
    exchange(p, start, labels, e)
    prompt = outward(p, e)
    e, flux = pair.echo.step(p, e, flux)
    prior = detect(e)
    exchange(p, finish, labels, e)
    assert prior == detect(e)
    released = outward(p, e)
    release_inside = [str(e[i]) for i in (4, 6)]
    after, _ = pair.echo.step(p, e, flux)
    return dict(
        prepare=list(start),
        release=list(finish),
        pending_thirds=prompt,
        released_thirds=released,
        labels_restored=labels == before,
        prior_and_release=prior,
        next=detect(after),
        inside_4_6=release_inside,
    )


def first_flux(p, before, word):
    """Mean-field differences on the first free comparison of a parked launch."""
    e = [F(0)] * len(p["taps"])
    exchange(p, word, before.copy(), e)
    u, flux = pair.echo.step(p, e, [F(0)] * len(p["ids"]))
    assert e[23] == e[37] == 0
    b = [f * 6 / a for f, a in zip(flux, p["corners"], strict=True)]
    assert b[5] == 0
    inferred = (u[37] / H, (u[37] - u[23]) / H)
    assert inferred == (b[2], b[3])
    # Integrated symmetric face energy flux on the two oriented links, before 1/kappa.
    j = [
        H * (u[i] + e[i]) * (b[2] + b[g]) / 4
        for i, g in zip(LISTEN, [3, 5], strict=True)
    ]
    return dict(
        electric=detect(u),
        magnetic_2_3=list(map(str, inferred)),
        signed_transfer_23_37=list(map(str, j)),
    )


def det(t, key):
    a, c = map(F, t["six"][key])
    b, d = map(F, t["seven"][key])
    assert [str(a + b), str(c + d)] == t["both"][key]
    return str(a * d - b * c)


def record(full=False):
    prev = (pair.HERE / "record.json").read_bytes()
    prior = json.loads(prev)
    assert prior == pair.record()
    p, labels, internal = pair.prepare(full)
    verify_chart(p, internal)
    closed = {
        name: pilot(p, labels, (), word)
        for name, word in (
            ("idle", ()),
            ("first", FIRST),
            ("second", SECOND),
            ("sum", FIRST + SECOND),
            ("difference", FIRST + SECOND[::-1]),
        )
    }
    assert all(
        row["labels_restored"] and not row["released_thirds"] for row in closed.values()
    )
    assert closed["first"]["next"] == closed["second"]["next"]
    assert closed["difference"]["next"] == closed["idle"]["next"]
    shots = {"six": (6,), "seven": (7,), "both": (6, 7)}
    leaked = {name: pilot(p, labels, word, word[::-1]) for name, word in shots.items()}
    controls = {
        "immediate_undo": pilot(p, labels, (6, 7, 7, 6)),
        "delayed": pilot(p, labels, (), (6, 7)),
        "unreturned": pilot(p, labels, (6, 7)),
        "masked": pilot(p, labels, (4, 6, 7), (7, 6, 4)),
    }
    flux = {
        name: first_flux(p, labels, word)
        for name, word in (
            ("first_rim", FIRST),
            ("six", (6,)),
            ("seven", (7,)),
            ("both", (6, 7)),
        )
    }
    # Frozen control applies to all faces, holding the step and incidence fixed.
    changed = {**p, "corners": [F(k * k, 6) for k in p["corners"]]}
    altered = first_flux(changed, labels, FIRST)
    assert altered["electric"] != flux["first_rim"]["electric"]
    return dict(
        release=prior["release"],
        run=prior["run"],
        shot=prior["shot"],
        manifest_sha256=prior["manifest_sha256"],
        source_sha256=sha256(prev).hexdigest(),
        sample_sha256=pair.echo.native.DIGEST,
        extra_row_sha256=pair.tick.DIGEST,
        contacts={str(i): p["taps"][i][:6] for i in [*internal, *LISTEN]},
        read_order=list(LISTEN),
        closed=closed,
        reversed_after_one=leaked,
        det_at_release=det(leaked, "prior_and_release"),
        det_next=det(leaked, "next"),
        controls=controls,
        first_transfers=flux,
        squared_area_rim=altered,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = record(args.full)
    if args.verify:
        assert json.loads((HERE / "record.json").read_bytes()) == result
        print("Verified the closed turns, transferred energy and timed reversals.")
    else:
        print(json.dumps(result, indent=2))
