"""Verify the nine optical scatters, the independent prices, and the mass contrast."""

from collections import Counter
from fractions import Fraction as F
from itertools import permutations
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
BASE = runpy.run_path(str(HERE.parent / "read.py"))
A, B, C, T = BASE["A"], BASE["B"], 32676887, BASE["T"]
PORTS = (A, B, C)
BRANCH = (32676874, 32676879, 32676876, 32676889, 32676894, 32676893, 32676882, C)
load, peers, inbound = (BASE[k] for k in ("load", "neighbours", "inbound"))


def ticket(u, v):
    return [peers(u).index(v), 3 + inbound(v).index(u)]


def decode_prefix(raw, start):
    words = bytes.fromhex(raw)
    assert len(words) % 2 == 0
    route = [start] if words else []
    for out, got in zip(words[::2], words[1::2], strict=True):
        u = route[-1]
        v = peers(u)[out]
        assert BASE["working"](u) and BASE["working"](v) and [out, got] == ticket(u, v)
        route.append(v)
    return route


def work(panel):
    result = {}
    for key, (free, topup) in panel.items():
        u = int(key)
        attempts = free + [topup]
        for k, (out, got) in enumerate(attempts):
            v = peers(u)[out]
            assert [out, got] == ticket(u, v)
            assert out == (attempts[0][0] + k) % 3
        # The failed next issue, followed by a successful one-grant refill, leaves
        # exactly one resident at refusal. The initial holding and door follow.
        result[u] = 1 + len(free), attempts[0][0]
    return result


def push(state, u, v, pair):
    n, k = state[u]
    m, h = state[v]
    assert pair == ticket(u, v) and n >= 2 and peers(u)[k] == v
    state[u] = n - 1, (k + 1) % 3
    state[v] = m + 1, h


def check_knobs(d):
    charge = load(HERE.parents[2] / "charge/books.json.gz")
    q, offsets = BASE["CHARGE"]["calibrate"](charge)
    assert [q.get(u, 0) for u in BRANCH] == [0, 0, 0, 0, 2, 0, 1, 0]
    assert set(q.get(u, 0) for u in PORTS) == {0} and q[T] == 1
    guide = load(HERE.parent / "guide.json.gz")
    optical = load(HERE.parent.parent / "field_release/books.json.gz")
    parent = load(HERE.parent / "held.json.gz")
    outside = {u: peers(u)[(peers(u).index(T) + 1) % 3] for u in PORTS}
    probes = set(BRANCH) | set(PORTS) | {T, *outside.values()}
    keys = set()
    observed = {}
    for turn in (1, -1):
        prefix = BASE["path_of"](optical["runs"][f"{turn}/flight"][0]["history"], 1940)
        for i in PORTS:
            if i == A:
                route = guide[: guide.index(BASE["SWITCH"]) + 1] + [A]
            elif i == C:
                route = guide[: guide.index(BRANCH[0])] + list(BRANCH)
            else:
                route = guide
            for arm in ("flight", "direct", "miss", "blank"):
                path = prefix[:-1] + route + [T]
                if arm == "miss":
                    path = path[: path.index(2011) + 1]
                elif arm == "direct":
                    path = [i, T]
                elif arm == "blank":
                    path = []
                assert path == decode_prefix(
                    d["prefixes"][f"{turn}/{i}/{arm}"], i if arm == "direct" else 1940
                )
                assert len(path) == 0 or path[-1] in (2011, T)
                for j in PORTS:
                    sign = {A: 1, B: 0, C: -1}[j]
                    if i in (A, B):
                        old = parent[str(i)]["trials"][f"{turn}/{sign}/{arm}"][
                            "science"
                        ]
                        oldpath = (
                            BASE["path_of"](old, i if arm == "direct" else 1940)
                            if old
                            else []
                        )
                        assert oldpath == path + (
                            [j] if arm in ("flight", "direct") else []
                        )
                    for held in (0, 1):
                        key = f"{turn}/{i}/{j}/{held}/{arm}"
                        keys.add(key)
                        trial = d["trials"][key]
                        state = work(trial["opening"])
                        assert set(state) == probes and all(
                            n == 1 for n, _ in state.values()
                        )
                        assert all(
                            peers(u)[state[u][1]]
                            == (outside[u] if held and u != i else T)
                            for u in PORTS
                        )
                        assert peers(T)[state[T][1]] == j
                        assert (q[T] + offsets[T][state[T][1]] - sign) % 3 == 0
                        initial = state.copy()
                        if arm == "direct":
                            state[i] = (2, state[i][1])
                        local = {u: [] for u in PORTS + (T,)}
                        for u, v in zip(path, path[1:]):
                            out, inc = ticket(u, v)
                            if u in state:
                                n, k = state[u]
                                assert n >= 2 and k == out
                                state[u] = n - 1, (k + 1) % 3
                            if v in state:
                                n, k = state[v]
                                state[v] = n + 1, k
                            if u in local:
                                local[u].append(out)
                            if v in local:
                                local[v].append(inc)
                        if arm in ("direct", "flight"):
                            assert state == work(trial["incidence"])
                            push(state, T, j, trial["payout"])
                            assert state == work(trial["before_reply"])
                            v = outside[j] if i == j or held else T
                            push(state, j, v, trial["reply"])
                            local[T].append(trial["payout"][0])
                            local[j] += [trial["payout"][1], trial["reply"][0]]
                            if v == T:
                                local[T].append(trial["reply"][1])
                            assert trial["payout"] == ticket(T, j)

                            # Price the local holding and door independently. An input
                            # grant on either source has zero calibrated stock coefficient.
                            def signed_change(u, state_value):
                                n, h = state_value
                                first_n, first_h = initial[u]
                                table = offsets.get(u, [0, 0, 0])
                                return (
                                    (n - first_n) * q.get(u, 0)
                                    + table[h]
                                    - table[first_h]
                                ) % 3

                            before = work(trial["incidence"])
                            expected = {T: 1, i: 2}
                            if arm == "flight" and i == C:
                                expected.update(
                                    {32676889: 1, 32676894: 2, 32676893: 2, 32676882: 1}
                                )
                            assert {
                                u: k
                                for u in probes
                                if (k := signed_change(u, before[u]))
                            } == expected
                            assert signed_change(T, state[T]) == (1 if v != T else 2)
                            price = int(not trial["final"][str(T)][0])
                            assert price == int(i == j or held)
                            assert observed.setdefault((held, i, j), price) == price
                        assert trial["target_book"] == bytes(local[T]).hex()
                        assert trial["receiver_book"] == bytes(local[j]).hex()
                        assert state == work(trial["final"])
    assert set(d["trials"]) == keys and len(keys) == 144
    return observed


def contrasts(z):
    pairs = list(zip(PORTS, (*PORTS[1:], PORTS[0]), strict=True))
    symmetric = {(i, j): z[i, i] + z[j, j] - z[i, j] - z[j, i] for i, j in pairs}
    cycle = sum(z[i, j] - z[j, i] for i, j in pairs)
    return symmetric, cycle


def test_masses(z):
    d, loop = contrasts(z)
    assert set(d.values()) == {2} and loop == 0
    # PDG central masses; the result is invariant under all six port assignments.
    masses = tuple(map(F, ("0.51099895069", "105.6583755", "1776.93")))
    for assignment in permutations(masses):
        m = dict(zip(PORTS, assignment, strict=True))
        coef = Counter()
        for i, j in d:
            w = (m[j] - m[i]) / (m[j] + m[i])
            coef[i, j] += 1 + w
            coef[j, i] += -1 + w
            coef[i, i] -= w
            coef[j, j] -= w
        gap = abs(sum(c * z[ij] for ij, c in coef.items()))
        bound = gap / sum(map(abs, coef.values()))
        assert F("0.2197068") < bound < F("0.2197069")
    # Example calibration with fixed common reciprocal-energy offset. Incoming
    # inverse energy = 2/3, target rest energy 3/2 and outward axes 120° apart.
    for i in PORTS:
        for j in PORTS:
            cosine = 1 if i == j else -F(1, 2)
            assert 1 + z[i, j] == F(2, 3) + (1 + cosine) / F(3, 2)
    print(
        "Lepton masses require at least",
        float(bound),
        "change in one of the nine price units.",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = check_knobs(load(HERE / "books.json.gz"))
    matrices = [{(i, j): data[h, i, j] for i in PORTS for j in PORTS} for h in (0, 1)]
    test_masses(matrices[0])
    assert contrasts(matrices[1]) == (
        {pair: 0 for pair in contrasts(matrices[0])[0]},
        0,
    )
    print(
        "Same one-receipt scatters; the return-price contrasts change from (2,2,2) to (0,0,0)."
    )
