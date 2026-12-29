"""Check all funded words, catcher job prices, and the additive-transfer tests."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PREV = run_path(str(HERE.parents[4] / "openwave/charge/three_arm/read.py"))
load, verify = PREV["load"], PREV["READ"]["verify"]


def analyze(shot, roster, workers, stops):
    stock, hand, income = Counter({u: 1 for u in workers}), {}, Counter()
    stages = []
    for stage in shot["stages"]:
        added = Counter(stage["grants"])
        for name, word in stage["books"].items():
            u = int(name)
            n = stock[u] + added[u]
            for code in bytes.fromhex(word):
                if code % 8 < 3:
                    assert n >= 2
                    n -= 1
                else:
                    n += 1
        flow, loss = verify(stage, roster, stock, hand)
        assert loss == (len(stage["grants"]) == 3 and stage["grants"] == [32670723] * 3)
        if loss:
            assert (
                sum(
                    n for (u, v, _), n in flow.items() if (u, v) == (33358340, 33358365)
                )
                == 1
            )
        arrivals = Counter()
        for (u, v, _), n in flow.items():
            assert u not in stops
            arrivals[v] += n
        income.update(arrivals)
        stages.append(arrivals)
    for u in stops:
        bids = shot["bids"][str(u)]
        assert income[u] == stock[u] and [v is not None for v in bids] == [
            n >= 2 - stock[u] for n in range(3)
        ]
        for v in filter(None, bids):
            sender, payee, sent, received, _, _ = v
            assert sender == u and roster[str(u)][0][sent % 8] == payee
            # Some unvisited recipients only occur during the price challenge;
            # their inward ticket is nevertheless an actual tagged receipt.
            assert (sent >> 3) == (received >> 3) and 3 <= received % 8 < 6
    return income, stages


def main():
    old = load(PREV["HERE"] / "books.json.gz")
    new = load(HERE / "books.json.gz")
    arms, workers, stops = old["arms"], old["parked"], old["stops"]
    donors = [arm[1] for arm in arms]
    hub, join = arms[0][0], arms[0][-1]
    candidate = 32676889
    assert candidate in arms[2]
    for priority, res in new.items():
        old_res = old["archive"][priority]
        for marks in ("0", "1"):

            def read(name):
                key = f"{marks}/{name}"
                use = res if key in res["shots"] else old_res
                return analyze(use["shots"][key], use["roster"], workers, stops)

            one = [read(f"single{i}")[0] for i in range(3)]
            dest = [next(u for u in stops if r[u]) for r in one]
            assert dest == [stops[0], stops[2], stops[1]]
            assert not read("blank")[0]
            for n in ("01", "02", "12", "joint"):
                inputs = [int(s) for s in n] if n != "joint" else [0, 1, 2]
                obs = read(n)[0]
                assert [obs[u] for u in stops] == [
                    sum(one[i][u] for i in inputs) for u in stops
                ]
                for u in (hub, join):
                    assert obs[u] == max(one[i][u] for i in inputs)
            assert [r[hub] for r in one] == [1, 2, 3] and read("joint")[0][hub] == 3
            assert [r[join] for r in one] == [1, 3, 2]
            for i, j in combinations_with_replacement(range(3), 2):
                pair = read(f"{i}{j}")[0]
                for first, second in ((i, j), (j, i)):
                    serial, stages = read(f"{first}/{second}")
                    assert pair == serial and stages[0] == one[first]
            for group, expected in {
                "00": (1, 0, 0),
                "11": (0, 1, 1),
                "22": (1, 1, 0),
                "000": (1, 0, 0),
                "111": (1, 1, 1),
                "222": (1, 1, 0),
                "0012": (1, 1, 1),
                "0112": (1, 1, 1),
                "0122": (1, 1, 1),
            }.items():
                obs = read(group)[0]
                assert tuple(obs[u] for u in stops) == expected
            for key, shot in res["shots"].items():
                if key.split("/")[0] != marks:
                    continue
                schedule = key.split("/")[1:]
                assert [r["grants"] for r in shot["stages"]] == [
                    [donors[int(s)] for s in group] for group in schedule
                ]
            obs, stages = read("1/1")
            assert (
                one[1][candidate] == 0 and stages[1][candidate] == obs[candidate] == 1
            )
            second = res["shots"][f"{marks}/1/1"]["stages"][1]
            donor_word = bytes.fromhex(second["books"][str(donors[1])])
            roster = res["roster"]
            assert (
                len(donor_word) == 1
                and roster[str(donors[1])][0][donor_word[0] % 8] == 32676866
            )
            w = bytes.fromhex(second["books"][str(candidate)])
            assert len(w) == 2 and roster[str(candidate)][1][w[0] % 8 - 3] == 32676866
            assert roster[str(candidate)][0][w[1] % 8] == 32676894
    # At the entrance hub, max of the weights is the entire Boolean table.
    # Verify sharp affine and zero-background upper bounds at all eight cuts.
    for mask in range(8):
        a, b, c = [(mask >> j) & 1 for j in range(3)]
        v = max(a, 2 * b, 3 * c)
        assert abs(F(1, 2) + b + 2 * c - v) <= F(1, 2)
        assert abs((a + 5 * b + 9 * c) / F(4) - v) <= F(3, 4)
    print("All nonrepeated pairs and the triple match the single-input catcher map.")
    print(
        "Repeated inputs 00,11,22 yield (1,0,0), (0,1,1), (1,1,0); the 111 and three four-input controls give (1,1,1)."
    )
    print(
        "In 1/1 the second grant bypasses the entrance and X receives from 32676866 and pays 32676894."
    )
    print(
        "At each junction the distinct-source receipt count is the maximum single count; sharp affine error 1/2, or 3/4 with fixed blank."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
