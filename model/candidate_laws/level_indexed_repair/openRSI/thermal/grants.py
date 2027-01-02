"""Forecast the two-donor reading at 19 from single releases on aperture 1486."""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BOOK = run_path(str(HERE / "books.py"))
D = BOOK["D"]
IDS = D["IDS"]
ONE = (483, 1)  # at 10
OTHER = (193, 0)  # at 3
PAIR = D["added"](ONE, OTHER)
FROZEN = "c87cfc232af357d429bfc2a602840a84b32406c8dc10473e6f01466b5b73c60e"
JOINT = "93500c9682943e01478bb2caf022bbd651bec3d342bfc5076d19e2768d07c918"


def fingerprint(y, z):
    return sha256(bytes(n for h in sorted(y) for n in (y[h], z[h]))).hexdigest()


def receipts(row):
    return sum(b >= 3 for b in bytes.fromhex(row[0]))


def singles(rows, starts):
    """Map every cleared door report to the measured one-grant answer at 19."""
    observations = {}
    for key, records, _ in rows:
        hand = starts[tuple(key)]
        BOOK["read"](hand, records, key[0], False)
        tally = [Counter() for u in IDS]
        for seq in records[:1040]:
            z = D["number"](hand)
            assert z not in observations and D["forest"](hand)
            observations[z] = hand, receipts(seq)
            nxt = []
            for h, counts, word in zip(hand, tally, seq, strict=True):
                paid = [b for b in bytes.fromhex(word) if b < 3]
                counts.update(paid)
                nxt.append((h + len(paid)) % 3)
            hand = tuple(nxt)
            assert D["number"](hand) == D["added"](z, ONE)
        assert hand == starts[tuple(key)]
        for counts, q in zip(tally, D["PAY"][:8], strict=True):
            assert counts == {0: q, 1: q, 2: q}
    assert len(observations) == 2080
    return observations


def forecast(obs):
    x = {z: hit for z, (_, hit) in obs.items()}
    y = {}
    for z, (h, _) in obs.items():
        h3, counts = D["advance"](h, tuple(int(u == 3) for u in IDS))
        assert h3 == obs[D["added"](z, OTHER)][0]
        y[z] = counts[0]  # unfunded 19 ends with its initial balance

    joint, same, predicted = Counter(), Counter(), {}
    for z in obs:
        after3 = x[D["added"](z, OTHER)]
        after10 = y[D["added"](z, ONE)]
        assert x[z] + after10 == y[z] + after3
        joint[x[z], after10] += 1
        same[x[z], y[z]] += 1
        predicted[z] = x[z] + after10
    assert joint == {(0, 0): 1456, (1, 0): 192, (0, 1): 432}
    assert same == {(0, 0): 1639, (1, 0): 9, (0, 1): 249, (1, 1): 183}
    p, q = (Q(sum(v.values()), len(obs)) for v in (x, y))
    independent = p * (1 - p) + q * (1 - q)
    shared = (p + q) * (1 - p - q)
    assert independent == Q(4197, 16900) and shared == Q(21, 100)
    assert (shared - independent) / 2 == -p * q == -Q(81, 4225)
    assert all(not v * x[D["added"](z, ONE)] for z, v in x.items())
    assert 2 * p * (1 - 2 * p) == Q(636, 4225)
    print("All starts. Independent variance", independent, "shared", shared)
    assert fingerprint(y, predicted) == FROZEN
    print("Frozen grant 3 and pair counts", FROZEN)
    return y, predicted, {z: x[z] + y[z] for z in obs}


def compare(rows, starts, predictions):
    _, predicted, separate = predictions
    visited = set()
    for key, _, records in rows:
        hand = starts[tuple(key)]
        z = D["number"](hand)
        hits, errors = [], []
        for j, seq in enumerate(records[:20], 1):
            assert z not in visited and predicted[z] == receipts(seq)
            if receipts(seq):
                hits.append(j)
            if separate[z] != receipts(seq):
                errors.append(j)
            visited.add(z)
            z = D["added"](z, PAIR)
        assert hits == [1, 6, 7, 12, 15, 18]
        assert errors == (hits if key[3] == 0 else [])
        assert z == D["number"](hand)
        BOOK["read"](hand, records, key[0], True)  # both ends and repeated cycle
    assert len(visited) == 40
    print("Priority reversed", rows[0][0][0], "matched 40/40. Separate control 34/40.")
    return visited


def verify(hand, seq, pr, paired):
    """Use both ends of each new payment and the balance at every local prefix."""
    order = D["PLAN"]["slots"](pr)
    out, arrived, end = Counter(), Counter(), []
    for i, (u, h, word) in enumerate(zip(IDS, hand, seq, strict=True)):
        extra = int(u == 3 or (paired and u == 10))
        for b in bytes.fromhex(word):
            if b < 3:
                assert h == b and extra > 0
                v = D["LINKS"][i][b]
                if v < 8:
                    out[u, IDS[v]] += 1
                h = (h + 1) % 3
                extra -= 1
            else:
                assert b < 6
                arrived[order[u][b - 3], u] += 1
                extra += 1
        assert extra == 0
        end.append(h)
    assert out == arrived
    return tuple(end)


def check_joint(reverse, starts, obs, predictions, visited):
    measured = D["loads"](HERE / "joint.json.gz", JOINT)
    assert [tuple(row[0]) for row in measured] == BOOK["KEYS"]
    y, pair = {}, {}
    for key, records in measured:
        if key[0] != reverse:
            continue
        z = D["number"](starts[tuple(key)])
        assert len(records) == 1040
        for three, both in records:
            assert z not in y
            for word, step, report in ((three, OTHER, y), (both, PAIR, pair)):
                end = verify(obs[z][0], word, key[0], step == PAIR)
                assert end == obs[D["added"](z, step)][0]
                report[z] = receipts(word)
            z = D["added"](z, ONE)
    assert len(y) == 2080 and (y, pair) == predictions[:2]
    assert fingerprint(y, pair) == FROZEN
    control = {h: obs[h][1] + y[h] for h in y}
    wrong = Counter((control[h], pair[h]) for h in y if control[h] != pair[h])
    assert wrong == {(0, 1): 183, (2, 1): 183}
    assert sum(control[h] != pair[h] for h in y.keys() - visited) == 360
    print(
        "At 19, matches 2080/2080 from 3 and 2040/2040 new pairs. Control errors", wrong
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--predict"]):
        raise SystemExit("Enable assertions. --predict reads the original data only.")
    assert IDS[0] == 19 and D["lap"](D["PAY"]) == tuple(1040 * (u == 10) for u in IDS)
    starts = BOOK["archives"]()
    data = D["loads"](
        HERE / "cycles.json.gz",
        "e28c0ed162301200042b44fa5514c11dd88c4a62b44c1279f4c6e2832779f3fc",
    )
    assert [tuple(row[0]) for row in data] == BOOK["KEYS"]
    for reverse in (False, True):
        rows = [row for row in data if row[0][0] == reverse]
        obs = singles(rows, starts)
        pred = forecast(obs)
        old = compare(rows, starts, pred)
        if not sys.argv[1:]:
            check_joint(reverse, starts, obs, pred, old)
