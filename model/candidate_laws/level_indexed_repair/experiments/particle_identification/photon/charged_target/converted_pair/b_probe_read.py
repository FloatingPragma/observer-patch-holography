"""Decode held B, D and X responses on the two paid endpoint-clock instruments.

Advances are cyclic shifts of independently framed local hit patterns. Fit each
setting on the endpoint standards; the internal donors and optical catches
remain held. Interpreting a rotor shift as electric requires a calibration of
that phase's coupling to the total charge of the same preparation.
"""

from math import gcd, lcm
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OPEN = run_path(str(HERE / "opened_x_read.py"))
T, B, D, X, N = (OPEN[k] for k in ("T", "B", "D", "X", "N"))
L, R = OPEN["NX"]
LINE = (T, B, D, X, R)
load, peers = OPEN["load"], OPEN["peers"]


def shift(base, word):
    """Earlier arrival is positive; test every cyclic alignment against data."""
    assert len(base) == len(word)
    candidates = [d for d in range(len(base)) if base[d:] + base[:d] == word]
    assert len(candidates) == 1
    return candidates[0]


def model(core, period, endpoints):
    """Use only the two endpoint phases and physical contact geometry."""
    t, r = endpoints
    assert set(core) in (set(LINE), set(LINE) | {N})
    assert {v for v in peers(T) if v in core} == {B}
    assert {v for v in peers(B) if v in core} == {T, D}
    assert {v for v in peers(R) if v in core} == {X}
    h = {T: t, B: 3 * t, D: 8 * t, X: 3 * r, R: r}
    h[N] = 3 * h[D] - h[B] - h[X] if N in core else 0
    h = {u: x % period for u, x in h.items()}
    for u in core:
        assert (3 * h[u] - sum(h.get(v, 0) for v in peers(u))) % period == 0
    return h


def joint(line, branch):
    """These torsion identities hold before choosing a character or phase origin."""
    period = (144, 368)

    def pair(u):
        return line[u], branch[u]

    def scale(k, v):
        return tuple(k * x % m for x, m in zip(v, period, strict=True))

    e = tuple((3 * d - x) % m for d, x, m in zip(pair(D), pair(X), period, strict=True))
    assert (
        e == (3, 251)
        and scale(631, e) == pair(X)
        and scale(434, e) == scale(6, pair(T))
    )
    # T spans one cyclic subgroup. R generates a second coset. All measured
    # pairs have equal residues modulo 8; the two cosets fill this subgroup.
    order = lcm(*period)
    subgroup = {scale(k, pair(T)) for k in range(order)}
    other = {
        tuple((a + b) % m for a, b, m in zip(v, pair(R), period, strict=True))
        for v in subgroup
    }
    assert len(subgroup) == 3312 and subgroup.isdisjoint(other)
    both = subgroup | other
    assert all((a - b) % 8 == 0 for a, b in both)
    assert len(both) == period[0] * period[1] // 8 == 6624
    assert all(pair(u) in both for u in (*LINE, N))
    assert lcm(*(m // gcd(x, m) for x, m in zip(e, period, strict=True))) == 1104
    equiv = {scale(k, e) for k in range(1104)}
    assert len(equiv) == 1104 and equiv <= both and len(both) // len(equiv) == 6
    assert all(scale(k, pair(T)) not in equiv for k in (1, 2, 3, 4, 5))
    assert scale(6, pair(T)) in equiv
    # Imposing E=0 makes the measured group cyclic of order six, generated
    # by T. Then B=3T, D=2T, X=0, N=−B. Imposing B=0 permits a surviving
    # third-turn D. Imposing 2B=D kills D; B may still be a half-turn.
    assert (
        tuple((a + b) % m for a, b, m in zip(pair(N), pair(B), period, strict=True))
        in equiv
    )
    assert scale(3, pair(T)) == pair(B) and scale(8, pair(T)) == pair(D)
    return e


def pattern(report, receiver, pilot, spec):
    """Use only O's own receiver book, framed by the K→O closure receipts."""
    hit, close = (OPEN["SLOT"](u, receiver) for u in (R, pilot))
    assert hit != close and report["gate"] > report["before"] >= 0
    slots = []
    n = 0
    for b in bytes.fromhex(report["word"]):
        if b == hit:
            n += 1
        else:
            assert b == close
            slots.append(n)
            n = 0
    warm, period = spec["warm"], spec["period"]
    assert n == 0 and warm == 21 and len(slots) == warm + 2 * period
    a = tuple(slots[warm : warm + period])
    assert a == tuple(slots[warm + period :])
    # The count is coprime to period, so a repeated proper divisor is impossible.
    assert sum(a) == {144: 1, 368: 3}[period] and gcd(sum(a), period) == 1
    return a


def values(state, weights, workers):
    return sum(
        weights[u] * stock
        + sum(weights[u] - weights.get(v, 0) for v in peers(u)[:door])
        for u, (stock, door) in state.items()
        if u in workers
    )


def recurring(spec, weights, receiver):
    """Prove the post-warm phase decoder on every full hand configuration."""
    from itertools import product

    workers = tuple(spec["workers"])
    period = spec["period"]
    assert set(peers(receiver)) & set(workers) == {R}
    trans = {}
    potentials = {}
    for hand in product(range(3), repeat=len(workers)):
        st = {u: (1, k) for u, k in zip(workers, hand, strict=True)}
        potentials[hand] = values(st, weights, workers) % period
        for source in workers:
            u = source
            h = list(hand)
            while u in workers:
                i = workers.index(u)
                v = peers(u)[h[i]]
                h[i] = (h[i] + 1) % 3
                u = v
            nxt = tuple(h)
            after = {v: (1, k) for v, k in zip(workers, nxt, strict=True)}
            assert (
                values(after, weights, workers) - potentials[hand]
            ) % period == weights[source]
            if source == T:
                trans[hand] = (nxt, u == receiver)
    image = set(trans)
    for _ in range(spec["warm"]):
        following = {trans[k][0] for k in image}
        assert len(following) < len(image)
        image = following
    assert {trans[k][0] for k in image} == image and len(image) == period
    assert {potentials[k] for k in image} == set(range(period))
    assert sum(trans[k][1] for k in image) == {144: 1, 368: 3}[period]


def verify(data):
    assert data["path"] == list(LINE) and data["leaf"] == N
    receiver, pilot = data["receiver"], data["pilot"]
    assert (receiver, pilot) == (32670725, 32670726)
    specs = data["probes"]
    assert set(specs) == {"line", "branch"}
    doses = {
        "empty": [],
        "T": [T],
        "2T": [T, T],
        "R": [R],
        "2R": [R, R],
        "B": [B],
        "D": [D],
        "X": [X],
        "3D": [D] * 3,
        "N": [N],
        "2B": [B, B],
        "3T": [T] * 3,
        "8T": [T] * 8,
        "B+X": [B, X],
        "B+X+N": [B, X, N],
    }
    assert data["doses"] == doses
    scopes = {label: set(spec["workers"]) for label, spec in specs.items()}
    assert scopes == {"line": set(LINE), "branch": set(LINE) | {N}}
    assert {s: v["period"] for s, v in specs.items()} == {"line": 144, "branch": 368}
    all_sites = set(LINE) | {N}
    refs = data["references"]
    registrations = {}
    for key, row in refs.items():
        first = OPEN["PRICED"](row["prices"], all_sites)
        assert key == "".join(str(first[u][1]) for u in (*LINE, N))
        assert set(row["tests"]) == set(doses)
        for label, spec in specs.items():
            period = spec["period"]
            wave = {
                dose: pattern(tests[label], receiver, pilot, spec)
                for dose, tests in row["tests"].items()
            }
            raw = {dose: shift(wave["empty"], w) for dose, w in wave.items()}
            calibrated = model(scopes[label], period, (raw["T"], raw["R"]))
            assert (
                raw["T"] == 1 and raw["2T"] == 2 and raw["2R"] == 2 * raw["R"] % period
            )
            assert all(
                raw[k] == sum(calibrated[u] for u in funds) % period
                for k, funds in doses.items()
            )
            assert wave["B"] == wave["3T"] and wave["D"] == wave["8T"]
            assert wave["2B"] != wave["D"] and wave["B"] != wave["empty"]
            assert wave["X"] != wave["3D"]
            assert wave["B+X+N"] == wave["3D"]
            assert (wave["B+X"] == wave["3D"]) == (label == "line")
            # Before the first closure O hears only optional R hits. After it
            # the archived word includes all warmup and observation receipts.
            whole = {
                k: (v[label]["before"], v[label]["gate"], v[label]["word"])
                for k, v in row["tests"].items()
            }
            assert all(before == 0 for before, _, _ in whole.values())
            assert whole["B"] == whole["3T"] and whole["D"] == whole["8T"]
            assert whole["3D"] == whole["B+X+N"] and whole["2B"] != whole["D"]
            assert (whole["3D"] == whole["B+X"]) == (label == "line")
            registrations[key, label] = (first, wave["empty"], calibrated)
    phases = {}
    for label, pair in (("line", (1, 55)), ("branch", (1, 47))):
        sets = [h for (_, s), (_, _, h) in registrations.items() if s == label]
        assert sets and all(h == sets[0] for h in sets)
        phases[label] = sets[0]
        recurring(specs[label], sets[0], receiver)
        assert (sets[0][T], sets[0][R]) == pair
    joint(phases["line"], phases["branch"])
    return optical(data, registrations)


def optical(data, registrations):
    from hashlib import sha256

    prior = load(HERE / "catch_origin.json.gz")["rows"]
    sites = set(LINE) | {N}
    receiver, pilot = data["receiver"], data["pilot"]
    old = run_path(str(HERE / "catch_origin_read.py"))
    decode = OPEN["J"]["COLD"]["BASE"]["BASE"]["decode_prefix"]
    seen = set()
    measured = {}
    for sense in (-1, 1):
        for case in ("flight", "last", "blank", "divert"):
            prev = prior[f"{sense}/" + ("B" if case == "last" else case)]
            start = {"blank": None, "last": B}.get(case, 1940)
            raw = prev["science"]
            path = decode(raw, start)
            if case == "blank":
                assert not path
            else:
                assert path[-3:] == [B, D, N if case == "divert" else X]
            words = old["bilateral"](path)
            for next_x in (L, R):
                key = f"{sense}/{case}/{next_x}"
                row = data["optical"][key]
                seen.add(key)
                assert row["prefixSHA256"] == sha256(bytes.fromhex(raw)).hexdigest()
                assert row["past"] == {
                    str(u): words.get(u, "") for u in sites | {receiver, pilot}
                }
                st = OPEN["PRICED"](row["prices"], sites)
                assert peers(X)[st[X][1]] == next_x
                pair = []
                for label in ("line", "branch"):
                    spec = data["probes"][label]
                    before, base, h = registrations[row["reference"], label]
                    assert before == {
                        u: (int(u not in {X, N}), st[u][1]) for u in sites
                    }
                    assert st == {
                        u: (
                            n
                            + int(
                                (case in ("flight", "last") and u == X)
                                or (case == "divert" and u == N)
                            ),
                            k,
                        )
                        for u, (n, k) in before.items()
                    }
                    test = row["tests"][label]
                    deposit = {"blank": "empty", "divert": "N"}.get(case, "X")
                    assert not row["past"][str(receiver)]
                    assert (
                        test
                        == data["references"][row["reference"]]["tests"][deposit][label]
                    )
                    assert (
                        test["before"]
                        == old["local_counts"](row["past"][str(receiver)])[0]
                    )
                    w = pattern(test, receiver, pilot, spec)
                    actual = shift(base, w)
                    # Every initial door is matched. Untouched held sites in
                    # the line mounting have zero weight. No source ID enters.
                    assert (
                        actual
                        == (
                            values(st, h, spec["workers"])
                            - values(before, h, spec["workers"])
                        )
                        % spec["period"]
                    )
                    pair.append(actual)
                measured[key] = tuple(pair)
    assert seen == set(data["optical"]) and len(seen) == 16
    for name in ("flight", "last", "blank", "divert"):
        got = {p for k, p in measured.items() if k.split("/")[1] == name}
        assert got == {
            (21, 141)
            if name in ("flight", "last")
            else (0, 248)
            if name == "divert"
            else (0, 0)
        }
    return measured


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify(load(HERE / "b_probe.json.gz"))
    print(
        "T and R standards fix both remote phase responses. Held B, D and X grants give "
        "(3,3), (8,8) and (21,141) slots on the 144- and 368-slot clocks. "
        "Flight and local catch return the X shift; the diverted catch measures (0,248)."
    )
    print(
        "On the joint phase group, X = 631 × (3D−X). Any additive reading "
        "that equates X with 3D loses the entire X phase."
    )
