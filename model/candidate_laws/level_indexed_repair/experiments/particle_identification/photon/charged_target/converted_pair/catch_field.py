"""Price the three faces at X before an identical work challenge on held backgrounds."""

from collections import Counter
from dataclasses import replace
from functools import cache
import gzip
import hashlib
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PREV = run_path(str(HERE / "incident_faces.py"))
OPEN = run_path(str(HERE / "opened_x.py"))
LAB, EXP, DRIVE, B, D, X, L, R, N = (
    OPEN[k] for k in ("LAB", "EXP", "DRIVE", "B", "D", "X", "L", "R", "N")
)
peers = LAB["peers"]
WATCH = (X, *peers(X))
FORK = 32676874


def face(v):
    first = v
    u = X
    path = []
    while not path or (u, v) != (X, first):
        assert u not in path
        path.append(u)
        nn = peers(v)
        u, v = v, nn[(nn.index(u) + 1) % 3]
    assert len(path) == 6
    return tuple(path)


FACES = tuple(face(v) for v in peers(X))
ALL = tuple(sorted(set().union(*FACES)))


@cache
def opening(width, turn, case, payee):
    name = {"dark": "blank", "divert": "flight"}.get(case, case)
    mesh, ids, starts = DRIVE["mount"](width, turn, name, "V-first")
    hand = mesh.hand.copy()
    hand[ids[X]] = peers(X).index(payee)
    landing = N if case == "divert" else X
    hand[ids[D]] = peers(D).index(landing)
    if case == "dark":
        route = []
    else:
        _, prefix, _ = PREV["reference"](turn, name)
        route = [*prefix, landing]
    return replace(mesh, hand=hand), ids, starts, route


@cache
def menu(width, turn, case, payee):
    mesh, ids, _, route = opening(width, turn, case, payee)
    out = Counter(route[:-1])
    held = set(route) | {X, D, payee}
    preset = {}
    if case == "last":
        # Only the long flight paid at FORK. Put this quiet door in its
        # post-passage orientation on the last-payer control.
        _, original, earlier = PREV["reference"](turn, "flight")
        assert {u for u in ALL if (earlier[u] - out[u]) % 3 and u != D} == {FORK}
        assert FORK in original and FORK not in route
        preset[FORK] = (int(mesh.hand[ids[FORK]]) + 1) % 3
        held.update(original)
    knobs = sorted(set(ALL) - held)
    ready = {u: (int(mesh.hand[ids[u]]) + out[u]) % 3 for u in ALL}
    ready.update(preset)
    fsum = PREV["contribution"]
    baseline = tuple(
        sum(fsum(f, u, ready[u]) for u in f if u not in knobs) for f in FACES
    )
    result = {baseline: {}}
    for u in knobs:
        next_result = {}
        for h in (ready[u], (ready[u] + 1) % 3, (ready[u] + 2) % 3):
            delta = tuple(fsum(f, u, h) if u in f else 0 for f in FACES)
            for values, s in result.items():
                dest = tuple(a + b for a, b in zip(values, delta, strict=True))
                choice = s if h == ready[u] else s | {u: h}
                if dest not in next_result or len(choice) < len(next_result[dest]):
                    next_result[dest] = choice
        result = next_result
    return {value: preset | choice for value, choice in result.items()}


def axis(centre):
    ret = {"centre": centre}
    for i in range(3):
        for label, sign in (("p", 1), ("m", -1)):
            ret[f"{label}{i}"] = tuple(
                v + sign * int(i == j) for j, v in enumerate(centre)
            )
    return ret


def design(width):
    common = set.intersection(
        *(set(menu(width, t, c, R)) for t in (-1, 1) for c in ("flight", "last"))
    )
    controls = [
        menu(width, t, c, v)
        for t in (-1, 1)
        for c, v in (("flight", L), ("last", L), ("dark", R), ("divert", R))
    ]
    choices = [
        c
        for c in common
        if set(axis(c).values()) <= common and all(c in m for m in controls)
    ]
    assert choices
    baseline = menu(width, 1, "flight", R)

    def score(c):
        costs = [len(baseline[f]) for f in axis(c).values()]
        return max(costs), sum(costs), c

    return min(choices, key=score)


def clocks(bank, ids):
    return {u: [int(bank.credit[ids[u]]), int(bank.debit[ids[u]])] for u in WATCH}


def prices(bank, ids, sites):
    return {u: EXP["assay"](bank, ids, u) for u in sites}


def release(bank, ids):
    before = clocks(bank, ids)
    child = LAB["reserve"](bank, [ids[X]])
    LAB["admit"](child, [ids[X]], limit=0)
    sent = int(child.debit.sum())
    while not child.settled and int(child.debit.sum()) == sent:
        child.advance(limit=1)
    difference = int(child.debit.sum()) - sent
    assert difference in (0, 1)
    pay = None
    if difference:
        assert child.debit[ids[X]] == before[X][1] + 1
        k = int(child.words(ids[X])[-1])
        v = peers(X)[k]
        assert child.credit[ids[v]] == before[v][0] + 1
        pay = [X, v, k, int(child.words(ids[v])[-1])]
    return dict(
        clocksBefore=before,
        clocksAfter=clocks(child, ids),
        pay=pay,
        after=prices(child, ids, WATCH),
    )


def trial(width, turn, case, payee, target):
    mesh, ids, starts, route = opening(width, turn, case, payee)
    hand = mesh.hand.copy()
    knobs = menu(width, turn, case, payee)[target]
    assert not set(knobs).intersection(route) and not set(knobs).intersection(
        (X, payee)
    )
    for u, h in knobs.items():
        hand[ids[u]] = h
    bank = LAB["SP"]["Settlement"](replace(mesh, hand=hand)).advance()
    assert bank.settled and not LAB["book"](bank)
    funds = [ids[u] for u in starts]
    bank = LAB["reserve"](bank, funds)
    if starts:
        code = "flight" if case == "divert" else case
        reference, prefix_path, _ = PREV["reference"](turn, code)
        LAB["admit"](bank, funds, limit=len(reference) // 4 + starts[0] % 2)
        prefix_history = LAB["book"](bank)
        assert DRIVE["READ"]["path_of"](prefix_history, starts[0]) == prefix_path
        prior_raw = EXP["RIG"]["serialize"](prefix_history, prefix_path)
        assert prior_raw == reference
    else:
        LAB["admit"](bank, funds)
        assert bank.settled and not LAB["book"](bank)
        prior_raw = ""
    prior = prices(bank, ids, ALL)
    landing = OPEN["FIRST"]["one"](bank, ids, D, route[-1]) if route else None
    history = LAB["book"](bank)
    actual = DRIVE["READ"]["path_of"](history, starts[0]) if history else []
    assert actual == route
    raw = EXP["RIG"]["serialize"](history, route)
    assert raw == prior_raw + (bytes(landing[2:]).hex() if landing else "")
    bank.advance()
    assert bank.settled and LAB["book"](bank) == history
    panel = prices(bank, ids, ALL)
    assert tuple(PREV["forecast"](f, panel) for f in FACES) == target
    response = release(bank, ids)
    assert (response["pay"] is None) == (case in ("dark", "divert"))
    if response["pay"]:
        assert response["pay"][:2] == [X, payee]
    return dict(
        source=case,
        settings=target,
        start=starts[0] if starts else None,
        priorSHA256=hashlib.sha256(bytes.fromhex(prior_raw)).hexdigest(),
        prior=prior,
        landing=landing,
        prefixSHA256=hashlib.sha256(bytes.fromhex(raw)).hexdigest(),
        knobs=knobs,
        caught=panel,
        **response,
    )


def inlet(width, donor):
    # The four inlet tests use identical opening doors, including all three
    # prospective payers. The sole initial intervention is one new grant.
    mesh, ids, _, _ = opening(width, 1, "dark", R)
    hand = mesh.hand.copy()
    for u in peers(X):
        hand[ids[u]] = peers(u).index(X)
    bank = LAB["SP"]["Settlement"](replace(mesh, hand=hand)).advance()
    assert bank.settled and not LAB["book"](bank)
    assert bank.stock[ids[X]] == 0 and all(bank.stock[ids[u]] == 1 for u in peers(X))
    initial = prices(bank, ids, ALL)
    u = X if donor == "direct" else donor
    bank = LAB["reserve"](bank, [ids[u]])
    LAB["admit"](bank, [ids[u]])
    assert bank.settled
    books = LAB["book"](bank)
    incidence = None
    if donor == "direct":
        assert not books
    else:
        assert set(books) == {u, X}
        assert DRIVE["READ"]["path_of"](books, u) == [u, X]
        incidence = [u, X, int(bank.words(ids[u])[-1]), int(bank.words(ids[X])[-1])]
    result = release(bank, ids)
    assert result["pay"][:2] == [X, R]
    return dict(
        initial=initial, caught=prices(bank, ids, ALL), incidence=incidence, **result
    )


def take(width):
    centre = design(width)
    choices = axis(centre)
    rows = {}
    for turn in (-1, 1):
        for case in ("flight", "last", "dark", "divert"):
            for label, target in (
                choices.items() if case in ("flight", "last") else (("centre", centre),)
            ):
                rows[f"{turn}/{case}/{label}"] = trial(width, turn, case, R, target)
            if case in ("flight", "last"):
                rows[f"{turn}/{case}/held"] = trial(width, turn, case, L, centre)
    return dict(
        faces=FACES,
        centre=centre,
        settings=choices,
        rows=rows,
        inlets={str(u): inlet(width, u) for u in (*peers(X), "direct")},
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    result = take(3)
    assert result == take(4)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "catch_field.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Both native collars reproduced 36 optical exposures and four one-station input calibrations; centre",
        result["centre"],
    )
