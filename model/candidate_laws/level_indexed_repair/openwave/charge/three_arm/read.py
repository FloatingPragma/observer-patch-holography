"""Read the three arms, catch prices and exact cyclic-phase comparison."""

from collections import Counter
from fractions import Fraction as F
import gzip
from itertools import permutations, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CHARGE = HERE.parents[2] / "experiments/particle_identification/charge"
READ = run_path(str(CHARGE / "read.py"))


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def inventory():
    raw = load(HERE / "books.json.gz")
    arms, stops = raw["arms"], raw["stops"]
    X, Y = arms[0][0], arms[0][-1]
    donors = [p[1] for p in arms]
    q, _ = READ["calibrate"](load(CHARGE / "books.json.gz"))
    assert [q.get(u, 0) for u in donors] == [0, 0, 0]
    assert [q.get(u, 0) for u in stops] == [2, 0, 1]
    workers = set(raw["parked"])
    assert all(len(p) == len(set(p)) == 17 and (p[0], p[-1]) == (X, Y) for p in arms)
    assert set.union(*(set(p) for p in arms)) == workers and len(workers) == 47
    assert not set(stops) & workers and len(set(stops)) == 3
    for priority, panel in raw["archive"].items():
        roster = panel["roster"]
        assert all(isinstance(u, str) and len(doors) == len(set(doors)) == 3 and
                   inputs == sorted([v for v in doors if v // 2 % 257 != 139], reverse=bool(int(priority)))
                   for u, (doors, inputs) in roster.items())
        expect = Counter((u, X) for u in donors)
        for p in arms:
            expect.update(zip(p, p[1:]))
        tails = roster[str(Y)][0]
        for tail, stop in zip(tails, stops, strict=True):
            expect.update([(Y, tail), (tail, stop)])
        assert len(expect) == sum(expect.values()) == 57
        assert set(panel["shots"]) == {
            f"{m}/{s}" for m in (0, 1) for s in
            ["blank", "joint", "single0", "single1", "single2",
             *("".join(map(str, p)) for p in permutations(range(3)))]}
        for label, arm in panel["shots"].items():
            marks, schedule = label.split("/")
            stock, hand = Counter(workers), {}
            stages = arm["stages"]
            planned = ([] if schedule == "blank" else [donors] if schedule == "joint" else
                       [[donors[int(schedule[-1])]]] if schedule.startswith("single") else
                       [[donors[int(j)]] for j in schedule])
            assert [r["grants"] for r in stages] == planned
            flow = Counter()
            for rec in stages:
                if len(rec["grants"]) == 1:
                    # At prior clearance the only new mobile funding is this admission.
                    assert all(n <= 1 for n in stock.values())
                funding = Counter(rec["grants"])
                for key, words in rec["books"].items():
                    u = int(key)
                    available = stock[u] + funding[u]
                    for event in bytes.fromhex(words):
                        if event % 8 < 3:
                            assert available >= 2
                            available -= 1
                        else:
                            available += 1
                directed, loss = READ["verify"](rec, roster, stock, hand)
                assert loss == 0
                for (u, v, _), n in directed.items():
                    flow[u, v] += n
            if len(schedule) == 3 or schedule == "joint":
                assert flow == expect
            assert all(stock[u] == 1 for u in workers)
            assert sum(stock[u] for u in stops) == sum(map(len, planned))
            for u in stops:
                bids = arm["bids"][str(u)]
                price = 2 - stock[u]
                assert [r is not None for r in bids] == [n >= price for n in range(3)]
                for paid in bids[price:]:
                    assert paid[0] == u and paid[4] == 1
                    v, out, inc = paid[1:4]
                    assert roster[str(u)][0][out % 8] == v and out // 8 == inc // 8
                    assert str(v) in roster and inc is not None
                    assert roster[str(v)][1][inc % 8 - 3] == u
            if schedule == "joint":
                words = {int(u): bytes.fromhex(w) for u, w in stages[0]["books"].items()}
                for u in (X, Y):
                    assert [x % 8 for x in words[u]] == [3, 4, 5, 0, 1, 2]
                for loop in arms:
                    for u in loop[2:-2]:
                        assert [v % 8 >= 3 for v in words[u]] == [True, False]
                    assert [v % 8 >= 3 for v in words[loop[1]]] == [False, True, False]
                    assert [v % 8 >= 3 for v in words[loop[-2]]] == [True, False, True, False]
                # For each fixed identification of donors with the three held deposits,
                # the observed intake and payout orders permit six arm assignments.
                ways = Counter()
                for first, second in product(permutations(range(3)), repeat=2):
                    destinations = tuple(second[arm_index] for arm_index in first)
                    ways[destinations] += 1
                assert set(ways.values()) == {6} and len(ways) == 6
                expected_tag = 7 if marks == "1" else 0
                assert [words[u][0] // 8 for u in stops] == [expected_tag] * 3
            if schedule == "012" and marks == "1":
                terminal_tags = [sum((list(bytes.fromhex(r["books"].get(str(u), ""))) for r in stages), [])
                                 for u in stops]
                assert [z[0] // 8 for z in terminal_tags] == [1, 7, 3]


def phase():
    # Common offsets cancel here. The three slots within each source are nine
    # charge units apart. A has charges -6,3,12; B has -9,0,9 in the earlier units.
    distributions = [(4, 4, 1), (2, 5, 2)]
    actual = []
    for w in distributions:
        difference = Counter()
        for i, j in product(range(3), repeat=2):
            difference[i - j] += w[i] * w[j]
        assert [difference[n] for n in range(-2, 3)] == [4, 20, 33, 20, 4]
        # Arm phases (-theta,0,theta) are cyclically reassigned. Their
        # differences are (theta,theta,-2 theta); choose 9 theta = 2π/3.
        residues = Counter()
        for i, j, k in product(range(3), repeat=3):
            residues[(i + j - 2 * k) % 3] += w[i] * w[j] * w[k]
        assert residues[1] == residues[2]
        # z + conjugate(z) = -1 for z = exp(2πi/3).
        c = F(residues[0] - residues[1], sum(residues.values()))
        actual.append(((1 + c) / 2, c))
    assert actual == [(F(13, 27), F(-1, 27)), (F(14, 27), F(1, 27))]
    # The best equal-step in-phase contrast: (1-c)^3(1+c) <= 27/16 on [-1,1].
    # 27-16(1-c)^3(1+c) = (2c+1)^2 (4c²-12c+11).
    for power, coeff in enumerate((11, 32, 0, -32, 16)):
        a, b = [1, 4, 4], [11, -12, 4]
        assert coeff == sum(x * b[power-i] for i, x in enumerate(a) if 0 <= power-i < len(b))
    return actual


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    inventory()
    deck = json.loads((HERE / "replay.json").read_text())
    assert (deck["id"], deck["rows"]) == ("three-arm-charge", ["OW-01"])
    assert [[v["value"] for v in frame["values"]] for frame in deck["frames"]] == [
        ["16 / 16 / 16", "6"], ["1 / 2", "−1 / 0 / +1"],
        ["57", "7,7,7 / 1,7,3"], ["+1 / −1", "0"]]
    print("The three 16-payment arms and separate catches reproduce on both receiver priorities.")
    print("Six routed assignments per fixed source-to-stop identification; full closure gets 57 payments.")
    print("Conditional paired-branch bright readings:", [str(x) for x, _ in phase()])
