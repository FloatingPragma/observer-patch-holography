"""A held input calibration at X and the optical payment which fills it.

Fit four outlet gains using only T, Z, C and N admissions. X is an interior
payer in this apparatus. Its entire 822-admission sample is held out of that
fit. Optical arrival and payout are separately priced, before any new
calibration grants. All currents are in the stated outlet standard.
"""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "joined_read.py"))
J, load, peers = (BASE[k] for k in ("J", "load", "peers"))
A, P, E, V, X, D, C, N, T, Z, W, M, B = (
    BASE[k] for k in ("A", "P", "E", "V", "X", "D", "C", "N", "T", "Z", "W", "M", "B")
)
CORE = (*BASE["CORE"], X)
NX = tuple(v for v in peers(X) if v != D)
OUT = {v for u in CORE for v in peers(u) if v not in CORE}
GROUPS = ((A,), (P,), (E, V), NX)
REF = {T: 1, Z: 1, C: 0, N: 0}
DOSE = 822
PRICED = BASE["FLUX"]["priced"]
SLOT = J["COLD"]["from_payer"]
ORIGINS = {(v, SLOT(u, v)): u for u in CORE for v in peers(u)}


def batch(row, dose):
    assert set(row) == {"opening", "final", "internal", "exits"}
    assert set(map(int, row["internal"])) == set(CORE)
    assert set(map(int, row["exits"])) == OUT
    first, last = (PRICED(row[k], CORE) for k in ("opening", "final"))
    sent, got, out = Counter(), Counter(), Counter()
    for u, (n, k) in first.items():
        assert n == 1
        n += dose.count(u)
        for byte in bytes.fromhex(row["internal"][str(u)]):
            if byte < 3:
                assert byte == k and n >= 2
                sent[u, peers(u)[k]] += 1
                n -= 1
                k = (k + 1) % 3
            else:
                got[ORIGINS[u, byte], u] += 1
                n += 1
        assert n == 1 and last[u] == (n, k)
    for v in OUT:
        word = bytes.fromhex(row["exits"][str(v)])
        out[v] = len(word)
        for byte in word:
            got[ORIGINS[v, byte], v] += 1
    assert got == sent and out.total() == len(dose)
    return out, sent


def calibrate(rows):
    assert len(ORIGINS) == 3 * len(CORE) and X not in OUT and set(NX) <= OUT
    hubs = {"C": C, "N": N, "D": D, "X": X}
    menu = {str(u): [u] * DOSE for u in CORE}
    for label, hub in hubs.items():
        menu[label + "3"] = [hub] * 3
        menu[label + "three"] = [u for u in peers(hub) if u in CORE]
    assert rows.keys() == {
        f"{c}/{label}" for c in ("blank", "flight", "last") for label in menu
    }
    original = None
    for case in ("blank", "flight", "last"):
        exposures = {k: rows[f"{case}/{k}"] for k in menu}
        measured = {}
        for k, dose in menu.items():
            row = exposures[k]
            assert row["opening"] == exposures[str(T)]["opening"]
            measured[k] = batch(row, dose)
            if k.isnumeric():
                assert row["opening"] == row["final"]
        # Only these four measured columns set the gain. No output at D or X
        # and no D/X admission values enter the linear solve.
        columns = [
            [sum(measured[str(u)][0][v] for v in group) for group in GROUPS]
            for u in REF
        ]
        gains, det = BASE["solve"](columns, [DOSE * h for h in REF.values()])
        assert det and gains == [3, 3, -3, -4]
        h = dict.fromkeys(OUT, 0)
        for group, gain in zip(GROUPS, gains, strict=True):
            h.update(dict.fromkeys(group, gain))
        for u in CORE:
            counts = measured[str(u)][0]
            h[u] = Fraction(sum(h[v] * counts[v] for v in OUT), DOSE)
            # Both dedicated X outlets see equal totals on every restored
            # batch. Any redistribution retaining their gain sum agrees here.
            assert counts[NX[0]] == counts[NX[1]]
        assert {u: h[u] for u in CORE} == REF | {D: -1, M: -2, W: 0, X: -3}
        for site, expected in ((D, (9, 63, 18, 246)), (X, (3, 21, 6, 630))):
            counts = measured[str(site)][0]
            assert tuple(sum(counts[v] for v in group) for group in GROUPS) == expected
        assert 3 * h[D] == h[X] and 3 * h[X] == h[D] + sum(h[v] for v in NX)
        assert all(3 * h[u] == sum(h[v] for v in peers(u)) for u in CORE)
        for label, hub in hubs.items():
            one, other = (label + s for s in ("3", "three"))
            external = [v for v in peers(hub) if v in OUT]
            assert exposures[one]["final"] == exposures[other]["final"]
            outs, issued = measured[one]
            comp, baseline = measured[other]
            assert issued == baseline + Counter({(hub, v): 1 for v in peers(hub)})
            assert outs == comp + Counter(external)
            if not external:
                assert exposures[one]["exits"] == exposures[other]["exits"]
            else:
                for v in OUT:
                    extra = Counter([SLOT(hub, v)]) if v in external else Counter()
                    words = [
                        Counter(bytes.fromhex(exposures[k]["exits"][str(v)]))
                        for k in (one, other)
                    ]
                    assert words[0] == words[1] + extra
        if original is not None:
            assert h == original
        original = h
    return original


def ticket(u, v):
    return [u, v, peers(u).index(v), SLOT(u, v)]


def payment(state, u, v):
    n, k = state[u]
    m, ready = state[v]
    assert n >= 2 and peers(u)[k] == v
    return state | {u: (n - 1, (k + 1) % 3), v: (m + 1, ready)}


def flights(rows, h):
    archived = load(HERE / "paired_star.json.gz")["trials"]
    handoffs = load(HERE / "first_handoff.json.gz")["rows"]
    sites = {D, B, N, X, *NX}
    checked = set()
    for sense in (-1, 1):
        for case in ("blank", "flight", "last"):
            original = archived[f"{sense}/{case}"]
            lit = case != "blank"
            prefix = original["prefixes"]["at_D" if lit else "final"]
            path = J["COLD"]["BASE"]["BASE"]["decode_prefix"](prefix, original["start"])
            assert (path[-2:] == [B, D]) if lit else not path
            # Altering D's opening cannot change T: the complete issue/receipt
            # prefix to D agrees, T has the same opening, and the last step
            # is D→X or D→N. Use T's independently priced optical cuts.
            endpoint = "at_D" if lit else "final"
            earlier_t, final_t = (
                J["price_panel"](original["prices"][cut])[T]
                for cut in ("base", endpoint)
            )
            t_change = BASE["value"](T, final_t, h) - BASE["value"](T, earlier_t, h)
            assert t_change == int(lit)
            for target in (X, N):
                key = f"{sense}/{case}/{target}"
                checked.add(key)
                row = rows[key]
                assert set(row) == {
                    "source",
                    "prefixSHA256",
                    "arrive",
                    "pay",
                    "before",
                    "available",
                    "after",
                    "clear",
                    "counts",
                }
                assert row["source"] == original["start"]
                assert row["prefixSHA256"] == sha256(bytes.fromhex(prefix)).hexdigest()
                first, at, paid, end = (
                    PRICED(row[k], sites)
                    for k in ("before", "available", "after", "clear")
                )
                assert (
                    first[D] == (1, peers(D).index(target))
                    and first[X][0] == first[N][0] == 0
                )
                if lit:
                    assert row["arrive"] == ticket(B, D) and row["pay"] == ticket(
                        D, target
                    )
                    assert at == payment(first, B, D) and paid == payment(at, D, target)
                    old = handoffs[f"{sense}/{case}/{D}/{target}"]
                    assert (
                        old["prefix"] == prefix
                        and old["arrive"] == row["arrive"]
                        and old["pay"] == row["pay"]
                    )
                    for k in ("before", "available", "after"):
                        assert {str(u): row[k][str(u)] for u in (D, target)} == old[k]
                else:
                    assert (
                        row["arrive"] is None
                        and row["pay"] is None
                        and first == at == paid
                    )
                assert row["after"] == row["clear"] and paid == end
                count = len(bytes.fromhex(prefix)) // 2 + int(lit)
                assert row["counts"] == [[count, count], [count, count]]
                assert end[target][0] == int(lit) and end[D][0] == 1
                delta = {
                    u: BASE["value"](u, end[u], h) - BASE["value"](u, first[u], h)
                    for u in (D, N, X)
                }
                assert delta == {
                    D: (2 if target == X else -1) * int(lit),
                    X: -3 * int(lit and target == X),
                    N: 0,
                }
                assert t_change + sum(delta.values()) == 0
    assert checked == set(rows) and len(checked) == 12


def one_cell():
    # Integer charges in thirds of e. Only X is required to be a single
    # member of this roster. D may be any sharp strictly negative integer in
    # these units: ratios larger than two and the roster bound 3 imply |D|=1.
    charged = [
        (d, k, w)
        for d in (1, 2, 3)
        for k in range(4)
        for w in (0, 1)
        if k - 3 * w < -2 * d
    ]
    assert charged == [(1, 0, 1)]
    # Values d≥2 cannot satisfy the comparison even at the roster minimum.
    assert -3 >= -2 * 2


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = load(HERE / "opened_x.json.gz")
    assert set(data) == {"settings", "flights"}
    h = calibrate(data["settings"])
    flights(data["flights"], h)
    one_cell()
    print(
        "Four original references calibrate the eight-worker detector. X's held batch reads −3 per grant."
    )
    print(
        "On complete flight and last-link controls, D→X leaves +2 at D and −3 at the newly occupied, settled X."
    )
