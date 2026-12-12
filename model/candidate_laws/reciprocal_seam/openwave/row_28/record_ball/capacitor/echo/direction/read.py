"""Resolve two one-step electric responses on the charged and primed copy."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from .. import read as echo
from ...tick import read as tick

HERE = Path(__file__).resolve().parent
TAPS = (4, 6, 7, 9, 21, 23, 37)
LISTEN = (21, 23, 37)


def prepare(full=False):
    patch, setup = echo.prepare(full)
    cut = json.loads((echo.native.HERE / "record.json").read_bytes())["cases"][0]
    inside = set(cut["inside"])
    rows, links, _ = echo.native.links(tick.expanded(full), inside | {echo.R[0]})
    labels = {x: echo.native.label(x, v) for x, v in rows.items()}

    # The exterior primer in echo.prepare changes neither launch endpoint.
    assert not inside.intersection((echo.R[1], echo.HELPER))
    for x, _, _, y, _, _ in cut["cut"]:
        term = echo.swap_term(labels[x], labels[y])
        assert term.flux == 1
        labels[x], labels[y] = term.left, term.right

    taps = patch["taps"]
    for i in TAPS:
        t = taps[i]
        assert links[t[0], t[3]] == t[:6]
    assert taps[6][:6] == setup["sender"]
    assert taps[23][3:6] + taps[23][:3] == setup["relay"]
    assert {taps[37][3], echo.R[0]} <= {t[3] for t in cut["cut"]}
    assert {y for x, y in links if x == echo.R[0]} == {taps[21][3], taps[23][0]}
    assert {y for x, y in links if x == echo.S[0] and y in inside} == {
        taps[6][3], taps[9][0]
    }
    # Exhaust the internal contacts. All attached faces have known indices.
    internal = [
        i for i, t in enumerate(taps) if t[0] in inside and t[3] in inside
    ]
    assert len(internal) == 13
    assert {tuple(sorted((taps[i][0], taps[i][3]))) for i in internal} == {
        (x, y) for x, y in links if x < y and {x, y} <= inside
    }
    ed = list(zip(patch["left"], patch["right"], strict=True))
    assert {j for i in internal for j in ed[i]} == {0, 1, 2, 3}
    assert all(i in internal for i, e in enumerate(ed) if {0, 1}.intersection(e))
    assert ed[21] == ed[23] == (2, 3) and ed[37] == (2, 5)
    assert patch["ids"][5] == 77340
    assert [ed.count((f, 2)) for f in (0, 1)] == [5, 5]
    assert [ed.count((f, 3)) for f in (0, 1)] == [1, 1]
    return patch, labels, internal


def launch(patch, labels, choices):
    """Exchange disjoint stocks on the charged copy, relative to an idle copy."""
    delta = [F(0)] * len(patch["taps"])
    taken = set()
    for i in choices:
        x, _, _, y = patch["taps"][i][:4]
        if taken.intersection((x, y)):
            raise ValueError("overlapping launch contacts")
        taken.update((x, y))
        delta[i] = F(echo.swap_term(labels[x], labels[y]).flux)
    return delta


def trial(patch, labels, choices):
    delta = launch(patch, labels, choices)
    assert all(delta[i] == 0 for i in LISTEN)
    response, _ = echo.step(patch, delta, [F(0)] * len(patch["ids"]))
    assert response[21] == response[23]
    # The relay uses the reverse of the stored orientation at 23.
    relay = F(20, 57) - response[23]
    return dict(
        launches=list(choices),
        writes=[int(delta[i]) for i in choices],
        difference=[str(response[i]) for i in LISTEN],
        relay=str(relay),
        reply=int(relay < F(22, 171)),
    )


def record(full=False):
    p, labels, internal = prepare(full)
    source = (echo.HERE / "record.json").read_bytes()
    assert json.loads(source) == echo.measure()
    trials = {
        name: trial(p, labels, taps)
        for name, taps in [
            ("idle", ()), ("sender", (6,)), ("second", (7,)),
            ("both", (6, 7)), ("other_sender_contact", (9,)),
            ("opposite", (4,)), ("cancel", (4, 6)), ("masked", (4, 6, 7)),
        ]
    }
    matrix = [
        [F(trials[key]["difference"][i]) for key in ("sender", "second")]
        for i in (1, 2)
    ]
    (a, b), (c, d) = matrix
    det = a * d - b * c
    assert det != 0 and trials["both"]["difference"][1:] == [str(a + b), str(c + d)]
    eps = F(1, 114)
    assert eps * (abs(a) + abs(b) + abs(c) + abs(d)) + 2 * eps**2 < abs(det)
    return dict(
        release=echo.native.stock.m.RELEASE,
        run=echo.native.stock.m.RUN,
        manifest_sha256=echo.native.stock.m.PIN,
        shot=0,
        echo_sha256=sha256(source).hexdigest(),
        extra_row_sha256=tick.DIGEST,
        contacts={str(i): p["taps"][i][:6] for i in TAPS},
        faces={str(i): [p["ids"][p[k][i]] for k in ("left", "right")] for i in TAPS},
        interior_taps=internal,
        changes_at=list(LISTEN),
        trials=trials,
        determinant_23_37=str(det),
        strict_difference_error=str(eps),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--full", action="store_true")
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = record(args.full)
    if args.verify:
        assert result == json.loads((HERE / "record.json").read_bytes())
        print("Verified the relay rank and the second electrode reading.")
    else:
        print(json.dumps(result, indent=2))
