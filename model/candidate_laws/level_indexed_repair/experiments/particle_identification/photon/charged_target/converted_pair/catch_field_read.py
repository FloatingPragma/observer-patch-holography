"""Read the three X-incident face coordinates from paid local door challenges.

Keep the enrolled optical preparation, X's ready door and the work unit fixed
when comparing opposite field settings. The face signal is a registered rotor
reading. Its interpretation as an electric field and the power/phase coupling
of a particular species require independent calibration.
"""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
INC = run_path(str(HERE / "incident_faces_read.py"))
OPEN = run_path(str(HERE / "opened_x_read.py"))
X, D, N, B = (OPEN[k] for k in ("X", "D", "N", "B"))
L, R = OPEN["NX"]
peers, load = OPEN["peers"], OPEN["load"]


def geometry():
    faces = []
    for first in peers(X):
        ring = [X, first]
        for _ in range(5):
            edge = peers(ring[-1])
            ring.append(edge[(edge.index(ring[-2]) + 1) % 3])
        assert ring.pop() == X and len(set(ring)) == 6
        faces.append(ring)
    assert len(set().union(*map(set, faces))) == 13 and [f[1] for f in faces] == [
        L,
        D,
        R,
    ]
    return faces


def delta(a, b):
    return tuple(y - x for x, y in zip(a, b, strict=True))


def det(rows):
    a, b, c = rows
    return sum(
        a[i] * (b[(i + 1) % 3] * c[(i + 2) % 3] - b[(i + 2) % 3] * c[(i + 1) % 3])
        for i in range(3)
    )


def shot(caught, after, row, lit, target):
    """One working grant at X, resolving the recipient on its own clock."""
    watch = {X, L, D, R}
    before = {u: caught[u] for u in watch}
    assert before[X] == (int(lit), peers(X).index(target))
    added = before | {X: (before[X][0] + 1, before[X][1])}
    if lit:
        expect = OPEN["payment"](added, X, target)
        assert row["pay"] == OPEN["ticket"](X, target)
    else:
        expect = added
        assert row["pay"] is None
    assert after == expect
    clocks = []
    for name in ("clocksBefore", "clocksAfter"):
        assert set(map(int, row[name])) == watch
        clocks.append({int(u): tuple(pair) for u, pair in row[name].items()})
    c0, c1 = clocks
    measured = []
    for u in (L, D, R):
        dwork = after[u][0] - before[u][0]
        assert delta(c0[u], c1[u]) == (dwork, 0)
        assert dwork == int(lit and u == target)
        measured.append(dwork)
    assert delta(c0[X], c1[X]) == (0, sum(measured))
    return tuple(measured)


def verify(data):
    from collections import Counter
    from hashlib import sha256

    assert set(data) == {"faces", "centre", "settings", "rows", "inlets"}
    faces = geometry()
    assert data["faces"] == faces
    sites = set().union(*map(set, faces))
    watch = {X, L, D, R}
    centre = tuple(data["centre"])
    assert centre == (-2, 3, 3)
    settings = {"centre": centre}
    for i in range(3):
        for s, direction in ((1, "p"), (-1, "m")):
            settings[f"{direction}{i}"] = tuple(
                x + s * (j == i) for j, x in enumerate(centre)
            )
    assert {k: tuple(v) for k, v in data["settings"].items()} == settings
    assert det([delta(centre, settings[f"p{i}"]) for i in range(3)]) == 1
    old = load(HERE / "catch_origin.json.gz")["rows"]
    decode = INC["BASE"]["REC"]["decode_prefix"]
    priced, survey = OPEN["PRICED"], INC["survey"]
    rows, seen = data["rows"], set()
    powers = {}
    for turn in (-1, 1):
        for case in ("flight", "last", "dark", "divert"):
            origin = {"last": "B", "dark": "blank"}.get(case, case)
            ref = old[f"{turn}/{origin}"]
            start = {"dark": None, "last": B}.get(case, 1940)
            raw = ref["science"]
            route = decode(raw, start)
            lit = case in {"flight", "last"}
            if case == "dark":
                assert not route and not raw
            else:
                assert route[0] == start and route[-3:] == [B, D, X if lit else N]
            payers = Counter(route[:-1])
            receivers = Counter(route[1:])
            menu = settings.keys() | {"held"} if lit else {"centre"}
            for label in menu:
                key = f"{turn}/{case}/{label}"
                row = rows[key]
                seen.add(key)
                target = L if label == "held" else R
                field = settings.get(label, centre)
                assert row["source"] == case and row["start"] == start
                assert row["prefixSHA256"] == sha256(bytes.fromhex(raw)).hexdigest()
                assert tuple(row["settings"]) == field
                knobs = {int(u): j for u, j in row["knobs"].items()}
                assert set(knobs) <= sites - set(route) - {X, D, target}
                caught = priced(row["caught"], sites)
                assert all(caught[u][1] == j for u, j in knobs.items())
                assert survey(faces, caught) == field
                assert row["clocksBefore"] == {
                    str(u): [receivers[u], payers[u]] for u in watch
                }
                powers[turn, case, label] = shot(
                    caught, priced(row["after"], watch), row, lit, target
                )
    assert seen == rows.keys() and len(seen) == 36
    for turn in (-1, 1):
        for case in ("flight", "last"):
            dark = powers[turn, "dark", "centre"]
            divert = powers[turn, "divert", "centre"]
            assert dark == divert == (0, 0, 0)
            base = powers[turn, case, "centre"]
            contrast = base[2] - dark[2]
            assert contrast == 1
            for i in range(3):
                hi = powers[turn, case, f"p{i}"]
                lo = powers[turn, case, f"m{i}"]
                assert hi == lo == base == (0, 0, 1)
                assert F(hi[2] - lo[2], 2 * contrast) == 0
                assert F(hi[2] + lo[2] - 2 * base[2], contrast) == 0
            assert powers[turn, case, "held"] == (1, 0, 0)
    signatures = inlets(data["inlets"], faces)
    single_payment(faces, signatures[D])
    landings(data, faces, signatures)
    return signatures


def inlets(rows, faces):
    sites = set().union(*map(set, faces))
    watch = {X, L, D, R}
    assert set(rows) == {str(u) for u in peers(X)} | {"direct"}
    initial = None
    signatures = {}
    for k, row in rows.items():
        first = OPEN["PRICED"](row["initial"], sites)
        if initial is None:
            initial = first
        assert first == initial
        assert first[X] == (0, peers(X).index(R))
        assert all(first[u] == (1, peers(u).index(X)) for u in peers(X))
        u = X if k == "direct" else int(k)
        funded = first | {u: (first[u][0] + 1, first[u][1])}
        caught = OPEN["PRICED"](row["caught"], sites)
        if u == X:
            assert caught == funded and row["incidence"] is None
            incoming = []
        else:
            assert caught == OPEN["payment"](funded, u, X)
            assert row["incidence"] == OPEN["ticket"](u, X)
            incoming = [u, X]
        assert row["clocksBefore"] == {
            str(v): [int(u != X and v == X), int(u != X and v == u)] for v in watch
        }
        sig = delta(INC["survey"](faces, first), INC["survey"](faces, caught))
        assert sig == tuple(
            INC["BASE"]["face_change"](f, INC["BASE"]["flow"](incoming)) for f in faces
        )
        signatures[u] = sig
        assert shot(caught, OPEN["PRICED"](row["after"], watch), row, True, R) == (
            0,
            0,
            1,
        )
    assert signatures == {X: (0, 0, 0), L: (1, -1, 0), D: (0, 1, -1), R: (-1, 0, 1)}
    a, b, c = (signatures[u] for u in (L, D, R))
    assert all(sum(col) == 0 for col in zip(a, b, c, strict=True))
    assert abs(a[0] * b[1] - a[1] * b[0]) == 1
    return signatures


def landings(data, faces, signatures):
    """Classify a difference without access to its source, cost, route or ticket."""
    from collections import Counter
    from hashlib import sha256
    from itertools import combinations

    survey, priced = INC["survey"], OPEN["PRICED"]
    sites = set().union(*map(set, faces))
    records = data["rows"]
    differences = {}
    for key, row in records.items():
        # This is the only information submitted to the classifier.
        prior, caught = (priced(row[name], sites) for name in ("prior", "caught"))
        differences[key] = delta(survey(faces, prior), survey(faces, caught))

    def classify(axes, measured):
        return frozenset(
            site
            for site, known in signatures.items()
            if all(known[i] == measured[i] for i in axes)
        )

    axes = tuple(a for n in (1, 2, 3) for a in combinations(range(3), n))
    blind = {a: {k: classify(a, obs) for k, obs in differences.items()} for a in axes}
    # Unblind from independent science journals and locally priced payments.
    # A quiet cut genuinely admits no new X unit; a rejected word is off-roster.
    original = load(HERE / "catch_origin.json.gz")["rows"]
    actual = {}
    for key, row in records.items():
        turn, case, _ = key.split("/")
        full = original[f"{turn}/" + {"last": "B", "dark": "blank"}.get(case, case)][
            "science"
        ]
        path = INC["BASE"]["REC"]["decode_prefix"](full, row["start"])
        prefix = full[:-4] if path else ""
        assert row["priorSHA256"] == sha256(bytes.fromhex(prefix)).hexdigest()
        prior, caught = (priced(row[n], sites) for n in ("prior", "caught"))
        if path:
            u, v = path[-2:]
            assert row["landing"] == OPEN["ticket"](u, v)
            assert caught == OPEN["payment"](prior, u, v)
            actual[key] = u if v == X else None
            assert (u, v) == (D, N if case == "divert" else X)
        else:
            assert row["landing"] is None and prior == caught and case == "dark"
            actual[key] = None

    all_axes = (0, 1, 2)
    predictions = blind[all_axes]
    detected = {k for k, guess in predictions.items() if guess == {D}}
    reached = {k for k, donor in actual.items() if donor == D}
    diverted = {k for k in actual if k.split("/")[1] == "divert"}
    dark = {k for k in actual if k.split("/")[1] == "dark"}
    assert (
        reached == detected and len(reached) == 32 and len(diverted) == len(dark) == 2
    )
    assert {k for k in actual if not predictions[k]} == diverted
    assert {k for k in actual if predictions[k] == {X}} == dark
    assert Counter(differences.values()) == {(0, 1, -1): 32, (0, 0, 1): 2, (0, 0, 0): 2}
    # Ask which *held* predictions survive omitting one or two faces.
    assert {a for a in axes if len(a) == 2 and blind[a] == predictions} == {(0, 2)}
    for a in axes:
        if len(a) == 2:
            assert all(classify(a, sig) == {site} for site, sig in signatures.items())
    assert all(blind[0, 1][k] == {X} and blind[1, 2][k] == {R} for k in diverted)
    assert {
        a
        for a in axes
        if len(a) == 1 and {k for k, v in blind[a].items() if v == {D}} == reached
    } == {(1,), (2,)}
    return predictions


def single_payment(faces, signature):
    """Enumerate physical payer doors. Every other payer has no face contribution."""
    from collections import defaultdict
    from itertools import combinations

    deposits = defaultdict(set)
    sites = set().union(*map(set, faces))
    for u in sites:
        for door, v in enumerate(peers(u)):
            sig = tuple(
                INC["contribution"](f, u, (door + 1) % 3)
                - INC["contribution"](f, u, door)
                for f in faces
            )
            assert sig == tuple(
                INC["BASE"]["face_change"](f, INC["BASE"]["flow"]([u, v]))
                for f in faces
            )
            deposits[sig].add((u, v))
    assert sum(map(len, deposits.values())) == 39
    zero = 0, 0, 0
    assert len(deposits[zero]) == 9
    # A payer elsewhere never changes any term in these face readings,
    # including when the working payee lies on one of the three faces.
    for sig, contacts in deposits.items():
        if sum(map(bool, sig)) == 2:
            assert len(contacts) == 1 and X in next(iter(contacts))
    assert len([s for s in deposits if sum(map(bool, s)) == 2]) == 6
    assert deposits[signature] == {(D, X)} and len(deposits[(0, 0, 1)]) == 4
    assert (D, N) in deposits[(0, 0, 1)]

    def projected(axes):
        return set().union(
            *(
                contacts
                for sig, contacts in deposits.items()
                if all(sig[i] == signature[i] for i in axes)
            )
        )

    assert [p for p in combinations(range(3), 2) if projected(p) == {(D, X)}] == [
        (1, 2)
    ]

    # A two-issue counterexample with real bilateral tickets at both ends
    # (the earlier instrument permits only X to issue during this gate).
    tests = load(HERE / "catch_bins.json.gz")["tests"]
    watch = {X, L, D, R}
    for turn in (-1, 1):
        for case in ("flight", "last"):
            row = tests[f"{turn}/{case}/{X}/2/2"]
            first, last = (OPEN["PRICED"](row[k], watch) for k in ("before", "after"))
            assert row["tickets"] == [OPEN["ticket"](X, R), OPEN["ticket"](X, L)]
            funded = first | {X: (first[X][0] + 2, first[X][1])}
            assert last == OPEN["payment"](OPEN["payment"](funded, X, R), X, L)
            assert first[X][1] == 2 and last[X][1] == 1
            twice = tuple(
                INC["contribution"](f, X, last[X][1])
                - INC["contribution"](f, X, first[X][1])
                for f in faces
            )
            assert twice == signature and first[D] == last[D]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify(load(HERE / "catch_field.json.gz"))
    print(
        "Held incidence lookup: 32 D arrivals, two off-roster diversions and two dark words indistinguishable from direct funding. The L,R face pair reproduces all full-word classifications."
    )
    print(
        "36 optical exposures: measured centre (−2,3,3) and six axial neighbours. "
        "The occupied X paid one work unit at R on all seven fixed-door settings. "
        "At the centre the changed door paid L; diversion and darkness gave zero."
    )
    print(
        "Three physical inlet currents have distinct rank-two face signatures. "
        "A direct X grant has zero signature. Every inlet paid the same unit at R."
    )
