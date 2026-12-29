"""Compare donor inventory and the physical delivery to a common R or L receiver.

The signed readings are from two outlet calibrations measured on an instrument
with B, D and X active. A one-grant experiment additionally measures actual
transferred work, local task prices, and the receiving inquiry. Counts have
their stated native units; electric coupling requires independent evidence.
"""

from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE / "opened_x_read.py"))
LAB = HERE.parents[4] / "openwave/charge/coverage/central/optical_product/catch"
CAL = run_path(str(LAB / "read.py"))
T, B, D, X, N = (OLD[k] for k in ("T", "B", "D", "X", "N"))
L, R = OLD["NX"]
U = CAL["U"]
WORKERS = (B, D, X)
SITES = {B, D, X, T, U, N, L, R}
load, peers, priced = OLD["load"], OLD["peers"], OLD["PRICED"]


def wirings():
    ref = load(LAB / "books.json.gz")["1/flight"]
    held, opened = (CAL["totals"](ref[k]) for k in ("held", "released"))
    for name in ("B", "D", "X"):
        assert sum(opened[name].values()) == 21
    qx = Fraction(held["X"][L], 8)
    assert qx == Fraction(3, 8)
    out = []
    for n in (0, Fraction(-1, 16)):
        den = opened["X"]
        g = (21 * qx - den[L] - n * den[N]) / den[T]
        h = {L: 8, R: 0, N: 8 * n, T: 8 * g, U: 0}
        for letter, u in (("B", B), ("D", D), ("X", X)):
            h[u] = sum(Fraction(c, 21) * h[v] for v, c in opened[letter].items())
        assert all(3 * h[u] == sum(h[v] for v in peers(u)) for u in WORKERS)
        assert (h[D], h[X]) == (1, 3)
        out.append(h)
    assert [h[B] for h in out] == [0, Fraction(1, 2)]
    return out


def price_change(a, b, h):
    def local(u, st):
        n, k = st[u]
        return h[u] * n + (
            sum(h[u] - h[v] for v in peers(u)[:k]) if u in WORKERS else 0
        )

    for u in SITES - set(WORKERS):
        assert a[u][1] == b[u][1]
    return {u: local(u, b) - local(u, a) for u in SITES}


def replay(prior, grants, tickets):
    c = Counter(grants)
    state = {u: (n + c[u], d) for u, (n, d) in prior.items()}
    for e in tickets:
        u, v = e[:2]
        assert u in WORKERS and v in SITES and e == OLD["ticket"](u, v)
        state = OLD["payment"](state, u, v)
    return state


def source_terms(source, mouth, h):
    result = dict.fromkeys(SITES, 0)
    walked = {B: (B, D, X, mouth), D: (D, X, mouth), X: (X, mouth)}[source]
    result[source] = h[source]
    for a, b in zip(walked, walked[1:]):
        result[a] -= h[b]
        result[b] += h[b]
    assert sum(result.values()) == h[source]
    return result


def report(row, target, observer, pilot):
    """Use an observer's own phase slots and the count before its setup closure."""
    assert observer in peers(target) and pilot in peers(observer)
    hit, close = (OLD["SLOT"](u, observer) for u in (target, pilot))
    assert hit != close
    slots = []
    n = 0
    for w in bytes.fromhex(row["word"]):
        if w == hit:
            n += 1
        else:
            assert w == close and n <= 1
            slots.append(n)
            n = 0
    assert len(slots) == 7 and n == 0 and slots[:4] == slots[3:]
    assert sum(slots[:3]) == 1
    hits = row["gate"] - row["before"] - 1
    assert hits >= 0
    return hits, tuple(slots)


def archive_scopes(data):
    assert data["workers"] == list(WORKERS) and set(data["watch"]) == SITES
    listeners = {int(u): pair for u, pair in data["detectors"].items()}
    assert listeners == {L: [32670739, 32670742], R: [32670725, 32670726]}
    standards = {}
    for target, observers in listeners.items():
        refs = data["calibration"][str(target)]
        standards[target] = {
            report(refs[str(n)], target, *observers): n for n in range(4)
        }
        assert set(standards[target].values()) == set(range(4))
        inferred = list(standards[target])
        assert inferred[0][1] == inferred[3][1] and inferred[0][0] + 1 == inferred[3][0]
    return listeners, standards


def trial(row, case, mouth, wirings, listeners, calibration):
    pre, prepared = (priced(row[k], SITES) for k in ("preSetup", "ready"))
    assert row["setupGrants"] == [D, D, B]
    assert [e[:2] for e in row["setupTickets"]] == [[D, B], [D, N], [B, U], [B, T]]
    assert replay(pre, row["setupGrants"], row["setupTickets"]) == prepared
    assert [peers(u)[prepared[u][1]] for u in WORKERS] == [D, X, mouth]
    assert [prepared[u][0] for u in WORKERS] == [
        1,
        1,
        int(case in ("flight", "last", "direct")),
    ]
    dose_list = {"empty": [], "B": [B], "D": [D], "X": [X], "3D": [D] * 3}
    readings = {}
    for dose, sitegrants in dose_list.items():
        record = row["tests"][dose]
        available, end = (priced(record[k], SITES) for k in ("admitted", "after"))
        assert replay(prepared, sitegrants, []) == available
        journal = record["tickets"]
        assert replay(prepared, sitegrants, journal) == end
        assert all(end[u][0] <= 1 for u in WORKERS)
        scan = tuple(
            calibration[v][report(record["rec"][str(v)], v, *listeners[v])]
            for v in (L, R)
        )
        assert scan == tuple(end[v][0] - prepared[v][0] for v in (L, R))
        for h in wirings:
            q = price_change(prepared, end, h)
            assert sum(q.values()) == sum(h[u] for u in sitegrants)
            assert q[L] == scan[0] * h[L] and q[R] == scan[1] * h[R]
            # Prices at the three active workers close the balance with the
            # independently priced outlet deposits, including N,T,U.
            assert sum(q[u] for u in WORKERS) == sum(h[u] for u in sitegrants) - sum(
                q[v] for v in SITES - set(WORKERS)
            )
            if len(sitegrants) == 1:
                s = sitegrants[0]
                route = {B: [B, D, X], D: [D, X], X: [X]}[s]
                if prepared[X][0]:
                    route = route + [mouth]
                    assert q == source_terms(s, mouth, h)
                assert [e[:2] for e in journal] == [
                    list(pair) for pair in zip(route, route[1:])
                ]
        if len(sitegrants) == 1:
            # Withhold all donor names, directions and prices: D compares just
            # its two local count increments after the common setup gate.
            d_clock = (sum(t[1] == D for t in journal), sum(t[0] == D for t in journal))
            recognized = {(1, 1): "B", (0, 1): "D", (0, 0): "X"}[d_clock]
            assert recognized == dose
        readings[dose] = scan
    return readings


def verify(data):
    from hashlib import sha256

    hearings = load(HERE / "paired_star.json.gz")["trials"]
    old = run_path(str(HERE / "catch_origin_read.py"))
    decode = OLD["J"]["COLD"]["BASE"]["BASE"]["decode_prefix"]
    listeners, calibration = archive_scopes(data)
    wires = wirings()
    phases = {}
    for sense in (-1, 1):
        for case in ("flight", "last", "stopped", "direct", "dark"):
            standard = "last" if case == "last" else "flight"
            source = B if case == "last" else 1940
            raw = hearings[f"{sense}/{standard}"]["prefixes"]["at_D"]
            if case == "dark":
                raw = ""
                source = None
            if case in {"flight", "last"}:
                raw += bytes(OLD["ticket"](D, X)[2:]).hex()
            route = decode(raw, source)
            words = old["bilateral"](route)
            for mouth in (L, R):
                key = f"{sense}/{case}/{mouth}"
                row = data["rows"][key]
                assert row["prefixSHA256"] == sha256(bytes.fromhex(raw)).hexdigest()
                watch = SITES | {a for p in listeners.values() for a in p}
                assert row["past"] == {str(u): words.get(u, "") for u in watch}
                scans = trial(row, case, mouth, wires, listeners, calibration)
                active = case in ("flight", "last", "direct")
                one = tuple(int(v == mouth and active) for v in (L, R))
                assert scans["empty"] == (0, 0) and all(
                    scans[k] == one for k in ("B", "D", "X")
                )
                # Both observers withhold the run label. Their entire paid
                # books compare within a mounting, including setup closure.
                tests = row["tests"]
                assert tests["B"]["rec"] == tests["D"]["rec"] == tests["X"]["rec"]
                expect_three = (1, 0) if mouth == L else (int(active), 1)
                assert scans["3D"] == expect_three
                if active and mouth == L:
                    assert tests["3D"]["rec"] == tests["X"]["rec"]
                    a, b = (priced(tests[s]["after"], SITES) for s in ("3D", "X"))
                    assert a[U][0] == b[U][0] + 1 and a[N][0] == b[N][0] + 1
                phases[key] = scans
    assert phases.keys() == data["rows"].keys() and len(phases) == 20
    for sense in (-1, 1):
        for mouth in (L, R):
            flight = data["rows"][f"{sense}/flight/{mouth}"]
            direct = data["rows"][f"{sense}/direct/{mouth}"]
            assert flight["past"][str(X)] != direct["past"][str(X)]
            for k in ("preSetup", "ready", "tests"):
                assert flight[k] == direct[k]
    return phases


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify(load(HERE / "inlet_sources.json.gz"))
    print(
        "One B, D or X grant on a retained catch delivered one paid unit "
        "to the same R or L input. The two remote reports agree for all three donors."
    )
    print(
        "Three D grants mimic one X with the L door, leaving further deposits "
        "at N and U. The R door separates the two; an empty X blocks single grants."
    )
