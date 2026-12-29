"""Recover oriented X contact counts from face probes, budgets and local clocks.
The twelve non-spoke perimeter bonds contribute separately counted traffic.
A direct grant at X changes its holding without a receipt. The rotor obeys
the ordinary cyclic rule throughout the gate, with no hand reset or hidden
withdrawal; X is working. No elapsed-time calibration is used.
"""

from collections import Counter
from itertools import pairwise
from pathlib import Path
from runpy import run_path
from typing import NamedTuple

HERE = Path(__file__).resolve().parent
FIELD = run_path(str(HERE / "catch_field_read.py"))
OPEN, INC = FIELD["OPEN"], FIELD["INC"]
X, L, D, R, B, N = (FIELD[k] for k in ("X", "L", "D", "R", "B", "N"))
PORTS = (L, D, R)
FACES = FIELD["geometry"]()
SITES = set().union(*map(set, FACES))
WATCH = {X, *PORTS}
EDGES = tuple(tuple(pairwise(f[1:])) for f in FACES)
load, priced = OPEN["load"], OPEN["PRICED"]


class Reading(NamedTuple):
    net: tuple
    incoming: tuple
    outgoing: tuple


def rim_signal(edges):
    """Only the signed perimeter counts enter here, positive for u→v."""
    assert len({frozenset((a, b)) for face in EDGES for a, b in face}) == 12
    assert all(
        any((a, b) in face or (b, a) in face for face in EDGES) for a, b in edges
    )
    return tuple(
        sum(edges.get((b, a), 0) - edges.get((a, b), 0) for a, b in face)
        for face in EDGES
    )


def decode(face_change, rim, net_sum, first_door, issues):
    f = tuple(a - b for a, b in zip(face_change, rim, strict=True))
    assert len(f) == 3 and sum(f) == 0
    # f0=JL−JR and f1=JD−JL. The net total fixes the common offset.
    j0, remainder = divmod(net_sum + f[0] - f[1], 3)
    assert remainder == 0, "inconsistent face, perimeter, or X budget readings"
    net = (j0, j0 + f[1], j0 - f[0])
    assert (
        sum(net) == net_sum and (net[0] - net[2], net[1] - net[0], net[2] - net[1]) == f
    )
    assert first_door in range(3) and issues >= 0
    cycles, extra = divmod(issues, 3)
    outgoing = tuple(cycles + int((i - first_door) % 3 < extra) for i in range(3))
    incoming = tuple(a + b for a, b in zip(net, outgoing, strict=True))
    assert min(incoming) >= 0
    return Reading(net, incoming, outgoing)


def finite_identity():
    """Check all generators of the telescoping face/work equations.

    Each ordinary payment advances only its payer's door. An outside payer
    changes no door on these rings and has no edge to X. A grant changes no
    door; a grant at X adds one holding and one counted admission. The
    identities therefore add across an arbitrary finite gate under these
    rules, without any bound on payment multiplicity or assumed order.
    """
    perimeter = {frozenset(e) for face in EDGES for e in face}
    for u in SITES:
        for k, v in enumerate(OPEN["peers"](u)):
            measured = tuple(
                INC["contribution"](face, u, (k + 1) % 3)
                - INC["contribution"](face, u, k)
                for face in FACES
            )
            currents = tuple(
                int((u, v) == (w, X)) - int((u, v) == (X, w)) for w in PORTS
            )
            a, b, c = currents
            boundary = (
                Counter({(u, v): 1}) if frozenset((u, v)) in perimeter else Counter()
            )
            expected = tuple(
                x + y
                for x, y in zip(
                    (a - c, b - a, c - b), rim_signal(boundary), strict=True
                )
            )
            assert measured == expected and sum(currents) == int(v == X) - int(u == X)


def panel_change(first, last):
    return FIELD["delta"](INC["survey"](FACES, first), INC["survey"](FACES, last))


def check_tickets(reading, tickets):
    """Validate against directional spoke words withheld from decode."""
    counts = Counter()
    for ticket in tickets:
        if ticket is not None:
            u, v = ticket[:2]
            assert list(ticket[:4]) == OPEN["ticket"](u, v)
            counts[u, v] += 1
    assert reading.incoming == tuple(counts[u, X] for u in PORTS)
    assert reading.outgoing == tuple(counts[X, u] for u in PORTS)


def both_modes(f, rim, start, end, grants, receipts, issues):
    dn = end[0] - start[0]
    budget = decode(f, rim, dn - grants, start[1], issues)
    clocks = decode(f, rim, receipts - issues, start[1], issues)
    assert budget == clocks and sum(budget.incoming) == receipts
    assert dn - receipts + issues == grants
    # If the issue/receipt totals are hidden, the fields and priced holding
    # recover the admission modulo three. A known integer interval of span
    # at most two therefore fixes its count uniquely.
    residue = (dn + f[0] - rim[0] - f[1] + rim[1]) % 3
    assert grants % 3 == residue
    assert end[1] == (start[1] + issues) % 3
    return budget


def optical():
    data = load(HERE / "catch_field.json.gz")
    results = Counter()
    for key, row in data["rows"].items():
        first, last = (priced(row[k], SITES) for k in ("prior", "caught"))
        ticket = row["landing"]
        # Only the directed perimeter event enters the decoder. For the
        # older single-landing instrument the prior X clocks are zero,
        # verified against the earlier source prefix through D.
        rim = Counter()
        if ticket and X not in ticket[:2]:
            rim[tuple(ticket[:2])] += 1
        f = panel_change(first, last)
        credit, issue = row["clocksBefore"][str(X)]
        answer = both_modes(f, rim_signal(rim), first[X], last[X], 0, credit, issue)
        check_tickets(answer, [ticket])
        results[answer.net] += 1
    assert results == {(0, 1, 0): 32, (0, 0, 0): 4}

    # The earlier last four-site panel follows a one-issue challenge. Only
    # X issued, so the other nine face reporters retain their prior doors.
    trials = {}
    for k, row in data["inlets"].items():
        first, caught = (priced(row[name], SITES) for name in ("initial", "caught"))
        stop = caught | priced(row["after"], WATCH)
        direct = int(k == "direct")
        for end, grants, clock, receipts in (
            (caught, direct, "clocksBefore", [row["incidence"]]),
            (stop, direct + 1, "clocksAfter", [row["incidence"], row["pay"]]),
        ):
            f = panel_change(first, end)
            result = both_modes(
                f, (0, 0, 0), first[X], end[X], grants, *row[clock][str(X)]
            )
            check_tickets(result, receipts)
            trials[k, clock] = (result, f, end[X][0] - first[X][0], grants)
    quiet, loop = trials["direct", "clocksBefore"], trials[str(R), "clocksAfter"]
    assert quiet[1:] == loop[1:] == ((0, 0, 0), 1, 1) and quiet[0].net == loop[
        0
    ].net == (0, 0, 0)
    assert quiet[0].incoming == quiet[0].outgoing == (0, 0, 0)
    assert loop[0].incoming == loop[0].outgoing == (0, 0, 1)
    return results


def binned():
    records = load(HERE / "catch_bins.json.gz")["tests"]
    for key, row in records.items():
        _, _, target, side, dose = key.split("/")
        side, dose = int(side), int(dose)
        first, last = (priced(row[name], WATCH) for name in ("before", "after"))
        assert first[X][1] == side
        # Only X was permitted to issue. All other rotor terms are fixed.
        # The sum of the three receiver clocks supplies the issue total;
        # the individual receiver totals are withheld from reconstruction.
        f = tuple(
            INC["contribution"](face, X, last[X][1])
            - INC["contribution"](face, X, side)
            for face in FACES
        )
        issues = sum(row["close"]) - sum(row["origin"])
        result = both_modes(f, (0, 0, 0), first[X], last[X], dose, 0, issues)
        check_tickets(result, row["tickets"])
        if int(target) == X and dose == 3:
            assert f == (0, 0, 0) and first[X] == last[X] and result.net == (-1, -1, -1)
        if int(target) == X and dose == 2 and side == 2:
            assert f == (0, 1, -1) and result.net == (-1, 0, -1)
    assert len(records) == 72


def checked_monitor(cut):
    """Both clocks are local: their dates need not agree on an edge."""
    rim_edges = {frozenset(e) for face in EDGES for e in face}
    spent = set()
    got = set()
    for name, allowed in (
        ("perimeter", rim_edges),
        ("spoke", {frozenset([X, v]) for v in PORTS}),
    ):
        for u, v, issue, receipt, i, j in cut[name]:
            assert frozenset([u, v]) in allowed and OPEN["ticket"](u, v) == [
                u,
                v,
                issue,
                receipt,
            ]
            assert i >= 1 and j >= 1 and (u, i) not in spent and (v, j) not in got
            spent.add((u, i))
            got.add((v, j))
    owner, kind, peer, date = cut["stop"]
    if kind == "opening":
        assert peer is None and date == 0 and not spent and not got
    else:
        assert any(
            (
                (u, v, i) == (owner, peer, date)
                if kind == "issued"
                else (v, u, j) == (owner, peer, date)
            )
            for u, v, _, _, i, j in cut["spoke"] + cut["perimeter"]
        )


def difference(first, last, key):
    a, b = (Counter(map(tuple, r[key])) for r in (first, last))
    assert a <= b
    return list((b - a).elements())


def gate(first, last):
    a, b = (priced(cut["prices"], SITES) for cut in (first, last))
    charges = last["grants"] - first["grants"]
    receipts, issues = FIELD["delta"](first["xClock"], last["xClock"])
    assert min(charges, receipts, issues) >= 0
    f = panel_change(a, b)
    external = difference(first, last, "perimeter")
    rim = rim_signal(Counter(e[:2] for e in external))
    reading = both_modes(f, rim, a[X], b[X], charges, receipts, issues)
    # The already decoded per-port counts face a separate direction-resolved
    # comparison; neither mode consumed any of these individual spoke tickets.
    check_tickets(reading, difference(first, last, "spoke"))
    return reading, f, rim


def full_panels():
    from hashlib import sha256

    data = load(HERE / "catch_current.json.gz")
    assert data["faces"] == FACES and set(data["runs"]) == {
        f"{s}/{c}" for s in (-1, 1) for c in ("flight", "last")
    }
    origin = load(HERE / "catch_origin.json.gz")["rows"]
    zero = (0, 0, 0)
    result = {}
    for key, run in data["runs"].items():
        sense, case = key.split("/")
        reference = origin[f"{sense}/" + ("B" if case == "last" else "flight")][
            "science"
        ]
        assert run["source"] == (1940 if case == "flight" else B)
        assert run["prefixSHA256"] == sha256(bytes.fromhex(reference)).hexdigest()
        path = INC["BASE"]["REC"]["decode_prefix"](reference, run["source"])
        assert path[-3:] == [B, D, X]
        cuts = run["cuts"]
        assert set(cuts) == {"opening", "at_D", "catch", "two", "three", "return"}
        for c in cuts.values():
            checked_monitor(c)
        assert cuts["opening"]["stop"] == [run["source"], "opening", None, 0]
        assert cuts["at_D"]["stop"] == [D, "received", B, 1] and cuts["catch"][
            "stop"
        ] == [X, "received", D, 1]
        assert cuts["two"]["stop"] == [X, "issued", L, 2] and cuts["three"]["stop"] == [
            X,
            "issued",
            D,
            3,
        ]
        assert cuts["return"]["stop"] == [X, "received", R, 2]
        # All comparable gate endpoints; "two", "three", "return" are
        # separate continuations of the same catch, never sequential cuts.
        measures = {}
        for i, start in enumerate(("opening", "at_D", "catch")):
            for stop in ("opening", "at_D", "catch", "two", "three", "return")[i + 1 :]:
                measures[start, stop] = gate(cuts[start], cuts[stop])
        q = measures["opening", "catch"]
        assert q[0] == Reading((0, 1, 0), (0, 1, 0), zero)
        assert q[2] == (0, 2 if case == "flight" else 1, 0)
        result[key] = q
        caught, f, rim = measures["at_D", "catch"]
        assert caught == q[0] and f == (0, 1, -1) and rim == zero
        two, f2, rim2 = measures["catch", "two"]
        assert f2 == f and rim2 == rim and two == Reading((-1, 0, -1), zero, (1, 0, 1))
        three, f3, rim3 = measures["at_D", "three"]
        assert (
            f3 == f
            and rim3 == rim
            and three == Reading((-1, 0, -1), (0, 1, 0), (1, 1, 1))
        )
        original, revolved = (cuts[n] for n in ("catch", "three"))
        # Full turns lie in the ambiguity of face changes and holding change.
        assert (
            priced(original["prices"], SITES)[X] == priced(revolved["prices"], SITES)[X]
        )
        assert (original["grants"], revolved["grants"]) == (0, 3)
        assert (original["xClock"], revolved["xClock"]) == ([1, 0], [1, 3])
        loop, f, rim = measures["catch", "return"]
        assert f == rim == zero and loop == Reading(zero, (0, 0, 1), (0, 0, 1))
    assert (
        len({v[0] for v in result.values()}) == 1
        and len({v[1] for v in result.values()}) == 2
    )
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    finite_identity()
    optical()
    binned()
    full_panels()
    print(
        "All 48 gates with full face panels agree with held spoke tickets in both modes."
    )
    print(
        "The 1940 and B sources produce the same one D arrival; perimeter deposits differ by one. "
        "A D arrival and two X payouts have the same face change but different signed currents."
    )
    print(
        "The R round trip has zero net and one payment each way. A full X turn shifts every net by −1."
    )
