"""Recover receipt groups from local books and test every allowed payer ranking."""

from itertools import groupby, permutations
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
MASKS = {2, 3, 6, 7, 10, 11, 14, 15}


def local_groups(stream, order):
    """Each uninterrupted run of incoming records ends before the following issue."""
    return [
        [order[(w & 7) - 3] for w in group]
        for incoming, group in groupby(
            bytes.fromhex(stream), key=lambda w: (w & 7) >= 3
        )
        if incoming
    ]


def ranks(groups):
    dates = []
    n = 0
    for i, g in enumerate(groups):
        if 45 in g:
            dates.append((i, n + g.index(45) + 1))
        n += len(g)
    return dates


def gap(groups, i, j, order):
    # Starting just after the earlier receipt and counting through the later one.
    before = order[: order.index(45)]
    companions = sum((peer in groups[j]) - (peer in groups[i]) for peer in before)
    return len(groups[i]) + sum(map(len, groups[i + 1 : j])) + companions


def main():
    data = json.loads(gzip.decompress((HERE / "receipts.json.gz").read_bytes()))
    for s in ("1500", "1501"):
        obj = data[s]
        order = obj["registeredOrder"]
        reference = obj["orders"][",".join(map(str, order))]
        assert set(map(int, reference)) == MASKS
        assert set(obj["orders"]) == {
            ",".join(map(str, p)) for p in permutations(order)
        }
        for key, arms in obj["orders"].items():
            candidate = tuple(map(int, key.split(",")))
            assert set(arms) == set(reference)
            for m, arm in arms.items():
                std = reference[m]
                groups = local_groups(arm["receiverWords"], candidate)
                assert [sorted(g) for g in groups] == [sorted(g) for g in std["groups"]]
                assert all(
                    g == sorted(g, key=candidate.index) and len(g) == len(set(g))
                    for g in groups
                )
                dates = ranks(groups)
                for (a, t), (b, u) in zip(dates, dates[1:]):
                    assert u - t == gap(std["groups"], a, b, candidate)
                src = [(w & 7) for w in bytes.fromhex(std["senderWords"])]
                receipts = [obj["senderPriority"][op - 3] for op in src if op >= 3]
                special = s == "1500" and m == "11"
                origin = std["openingCredits"][0]
                assert all(0 < t - origin <= len(receipts) for t in (1933, 1935))
                assert (
                    all(receipts[t - origin - 1] == 26 for t in (1933, 1935)) == special
                )
                assert dates[8][1] - dates[7][1] == (1 if special else 3)
                a, b = dates[7][0], dates[8][0]
                assert groups[a : b + 1] == (
                    [[45], [45]] if special else [[45], [43], [95], [45]]
                )
                assert dates[7][1] - dates[6][1] == 3
                if special:
                    assert dates[8][1] + std["openingCredits"][1] == 1965
        # Sensitivity control on the very same train and observer.
        if s == "1500":
            m = "11"
            control = set()
            for key, arms in obj["orders"].items():
                p = tuple(map(int, key.split(",")))
                r = ranks(local_groups(arms[m]["receiverWords"], p))
                control.add((r[3][1] - r[2][1], r[4][1] - r[3][1]))
            assert control == {(2, 3), (3, 2)}
        print(
            s,
            "8 source placements, 6 payer orders and all consecutive intervals verified",
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    main()
