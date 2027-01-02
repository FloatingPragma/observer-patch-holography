"""Blind readout at worker 3 and tests against the withheld neighbours."""

from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "period.py"))
V = P["READER"]
A, C = V["A"], V["C"]
DOORS = (6, 12, 0)


def repeated(log):
    cuts = [i for i, x in enumerate(log) if x == 0][256:17257]
    assert len(cuts) == 17001
    blocks = [log[i:j] for i, j in zip(cuts, cuts[1:])]
    p = V["period"](blocks[:16000])
    assert p <= 8000
    assert all(blocks[i] == blocks[i % p] for i in range(16000, 17000))
    return b"".join(blocks[:p])


def read_three(data):
    assert tuple(data["graph"][3]) == DOORS
    return repeated(A["local"](data, data, 3))


def calibrate():
    probes = {s: read_three(P["load"](seed)) for seed, s in ((63435, 3), (63436, 0), (63437, 12))}
    return C["calibrate"](3, 6, DOORS, probes)


def table(j):
    forecasts = {}
    for n in (1, 2, 3):
        for s in combinations(sorted(DOORS), n):
            price, rates = P["from_one_book"](j, s)
            signature = tuple(rates[u]/rates[3] for u in DOORS)
            assert signature not in forecasts
            forecasts[signature] = s, rates[3], price
    return forecasts


def identify(forecasts, log):
    issues, receipts = C["totals"](log)
    assert len(set(issues)) == 1
    signature = tuple(F(n, issues[0]) for n in receipts)
    sources, local_rate, prices = forecasts[signature]
    # The placement can also be found by the largest readings here.
    assert sorted(u for u, n in zip(DOORS, receipts, strict=True)
                  if n == max(receipts)) == list(sources)
    return list(sources), F(issues[0])/local_rate, [F(issues[0])*x/local_rate for x in prices]


def check():
    j = calibrate()
    assert j == P["local"](A["load"](63427))
    forecasts = table(j)
    assert len(forecasts) == 7
    # Conservation alone fixes all three ratios summed, even for joint deposits.
    assert {sum(row) for row in forecasts} == {3}
    assert len({rate for _, rate, _ in forecasts.values()}) == 5
    for seed in (63430, 63431, 63432, 63433, 63434, 63438, 63439):
        data = P["load"](seed)
        log = read_three(data)
        sources, turns, costs = identify(forecasts, log)
        assert sources == data["sources"]
        local_turns = log.count(0)
        print(seed, local_turns, sources, turns, costs)
        if seed < 63438:
            continue
        assert turns.denominator == 1
        assert (sources, int(turns), local_turns, costs) == P["PLANS"][seed]
        for u, cost in zip(sources, costs, strict=True):
            slot = data["intake"][u].index(3)
            raw = bytes.fromhex(data["tape"][u])
            for w in P["intervals"](raw, slot, 257, local_turns):
                sent, received = C["totals"](w.translate(A["CODE"]))
                assert sent == [turns]*3
                assert sum(sent)-sum(received) == cost
        if seed == 63438:
            assert log.count(3) == 4322


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
