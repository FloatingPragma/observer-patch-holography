"""Reconstruct all paid routes, cycle phases and next-probe distributions without the simulator."""

from collections import Counter, deque
from dataclasses import dataclass
from fractions import Fraction as F
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


@dataclass
class State:
    hand: dict
    stock: dict
    credit: dict
    debit: dict

    def routing(self, sites):
        return tuple((self.hand[h], self.stock[h]) for h in sites)


def discharge(panel, state, shot):
    sites = panel["sites"]
    payer, units, sink = shot["payer"], shot["units"], panel["sink"]
    assert [state.credit[h] for h in sites] == shot["credit"]
    assert [state.debit[h] for h in sites] == shot["debit"]
    hand, stock = state.hand.copy(), state.stock.copy()
    credit, debit = state.credit.copy(), state.debit.copy()
    stock[payer] += units
    # Solve the ordinary unlabeled router independently, one legal issue at a time.
    predicted = Counter()
    while any(v > 1 for v in stock.values()):
        u = next(h for h in sites if stock[h] > 1)
        j = hand[u]
        v = panel["doors"][str(u)][j]
        predicted[u, j] += 1
        hand[u] = (j + 1) % 3
        stock[u] -= 1
        if v != sink:
            stock[v] += 1

    got = Counter()
    issued = Counter()
    accepted = Counter()
    tapes = {}
    for u in sites:
        tape = bytes.fromhex(shot["words"][str(u)])
        tapes[u] = deque(tape)
        for word in tape:
            assert word < 6
            if word < 3:
                assert word == (state.hand[u] + debit[u] - state.debit[u]) % 3
                debit[u] += 1
                got[u, word] += 1
                v = panel["doors"][str(u)][word]
                issued[u, v] += 1
            else:
                credit[u] += 1
                v = panel["incoming"][str(u)][word - 3]
                assert v in sites
                accepted[v, u] += 1
    assert got == predicted
    assert accepted == Counter({e: n for e, n in issued.items() if e[1] != sink})
    assert sum(n for (u, v), n in issued.items() if v == sink) == shot["loss"]
    assert sum(stock.values()) + shot["loss"] == sum(state.stock.values()) + units
    route = []
    if units == 1:
        u = payer
        while tapes[u]:
            out = tapes[u].popleft()
            assert out < 3
            v = panel["doors"][str(u)][out]
            route.append((u, out))  # An exit retains its payer's physical door.
            if v == sink:
                break
            received = tapes[v].popleft()
            assert 3 <= received < 6 and panel["incoming"][str(v)][received - 3] == u
            u = v
        assert not any(tapes.values())
    return State(hand, stock, credit, debit), tuple(route)


def tv(x, y):
    assert sum(x.values()) == sum(y.values()) > 0
    return F(sum(abs(x[k] - y[k]) for k in x.keys() | y.keys()), 2 * sum(x.values()))


def run(key, panel):
    sites = panel["sites"]
    assert sites == [0, 7, 33, 65]
    for h in sites:
        assert panel["doors"][str(h)] == [
            v if v in sites else panel["sink"] for v in panel["physical"][str(h)]
        ]
    zero = dict.fromkeys(sites, 0)
    initial = State(
        dict(zip(sites, panel["hands"], strict=True)),
        dict.fromkeys(sites, 1),
        zero,
        zero,
    )
    current = initial
    cuts = []
    for book in panel["sequence"]:
        cuts.append(current)
        assert (book["payer"], book["units"], book["loss"]) == (0, 1, 1)
        current, _ = discharge(panel, current, book)
    start, n = panel["start"], panel["period"]
    keys = [c.routing(sites) for c in cuts]
    assert len(set(keys)) == len(cuts) == start + n
    assert current.routing(sites) == keys[start] and (start, n) == (0, 6)
    assert [current.debit[v] - cuts[start].debit[v] for v in sites] == [9, 3, 3, 3]
    cases = panel["cases"]
    assert len(cases) == n
    outcomes = {}
    start_source_counts = {}
    for i, case in enumerate(cases):
        for mode, expected in (
            ("blank", []),
            ("one", [1]),
            ("two", [2]),
            ("period", [n]),
            ("revive", [1] * n),
        ):
            state = cuts[start + i]
            rows = case[mode]["source"]
            assert [r["units"] for r in rows] == expected
            for shot in rows:
                assert shot["payer"] == 0 and shot["loss"] == shot["units"]
                state, _ = discharge(panel, state, shot)
            assert state.routing(sites) == keys[start + (i + sum(expected)) % n]
            start_source_counts[i, mode] = state.debit[0]
            for v in sites:
                shot = case[mode]["probes"][str(v)]
                assert (shot["payer"], shot["units"], shot["loss"]) == (v, 1, 1)
                _, route = discharge(panel, state, shot)
                assert route
                outcomes[i, mode, v] = route
    changes = {}
    for v in sites:
        before = [outcomes[i, "blank", v] for i in range(n)]
        for mode, d in (("one", 1), ("two", 2), ("period", n), ("revive", n)):
            after = [outcomes[i, mode, v] for i in range(n)]
            assert after == before[d % n :] + before[: d % n] and Counter(
                before
            ) == Counter(after)
            if mode == "one":
                changes[v] = sum(a != b for a, b in zip(before, after, strict=True))
                half = n // 2
                weights = Counter(range(half))
                shifted = Counter((i + 1) % n for i in range(half))
                assert (
                    tv(Counter(before[:half]), Counter(after[:half]))
                    == tv(weights, shifted)
                    == F(1, 3)
                )
    seed = int(key.split("/")[0])
    assert list(changes.values()) == ({1477: [6, 4, 5, 5], 2026: [6, 3, 4, 4]}[seed])
    # The phase, before the new source bit is chosen, is readable locally.
    residues = [cuts[start + i].debit[0] % 9 for i in range(n)]
    assert residues == {1477: [0, 1, 3, 4, 5, 8], 2026: [0, 1, 2, 3, 7, 8]}[seed]
    assert len(set(residues)) == n
    local_changed = []
    for v in sites:
        before, after = [
            [case[mode]["probes"][str(v)]["words"][str(v)] for case in cases]
            for mode in ("blank", "one")
        ]
        assert Counter(before) == Counter(after)
        local_changed.append(sum(a != b for a, b in zip(before, after, strict=True)))
    assert local_changed == {1477: [6, 4, 4, 4], 2026: [6, 3, 4, 3]}[seed]
    print(
        key,
        "source phase from 0's prior debits mod 9:",
        residues,
        "local phase-conditioned information (bits):",
        [str(F(x, n)) for x in local_changed],
    )
    # Absolute notebook positions deliberately retain evidence of the source pulse.
    absolute = tv(
        *(
            Counter(start_source_counts[i, mode] for i in range(n))
            for mode in ("blank", "one")
        )
    )
    assert absolute == F(1, n)
    vacancy = panel["vacancy"]
    hole = State(initial.hand, {**initial.stock, 0: 0}, zero, zero)
    restored, route = discharge(panel, hole, vacancy["refill"])
    assert not route and restored.routing(sites) == initial.routing(sites)
    for v in sites:
        _, a = discharge(panel, hole, vacancy["unfilled"][str(v)])
        _, b = discharge(panel, restored, vacancy["restored"][str(v)])
        _, c = discharge(panel, initial, vacancy["original"][str(v)])
        assert b == c == outcomes[0, "blank", v]
        if v == 0:
            assert not a and b
    print(
        key,
        "cycle",
        n,
        "one-dose changed phases at 0, 7, 33, 65:",
        list(changes.values()),
        "uniform fresh TV 0, half-cycle TV 1/3, absolute source-debit TV",
        absolute,
    )
    return {k: v for k, v in outcomes.items() if k[1] == "blank"}


def main():
    panels = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert set(panels) == {"1477/0", "1477/1", "2026/0", "2026/1"}
    result = {k: run(k, v) for k, v in panels.items()}
    assert all(result[f"{s}/0"] == result[f"{s}/1"] for s in (1477, 2026))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
