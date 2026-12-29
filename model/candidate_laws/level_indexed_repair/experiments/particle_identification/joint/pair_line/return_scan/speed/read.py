"""Decode bilateral books, compare the two releases and check the mass inverse."""

from collections import Counter
from fractions import Fraction as F
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "routes.py"))
J, X, P, C, REC = (R[k] for k in ("J", "X", "SCIENCE", "CLOCKS", "RECEIVER"))
base = run_path(str(HERE.parent / "read.py"))
peers = base["peers"]


def unpack(row):
    paid, heard = [], []
    for name, batches in row["words"].items():
        station = int(name)
        near, priority = row["charts"][name]
        assert list(peers(station)) == near
        # A boundary can omit an unused incoming port. Check every actual contact.
        for visit, raw in batches:
            for word in bytes.fromhex(raw):
                assert 0 <= word < 6
                event = (
                    (visit, station, near[word])
                    if word < 3
                    else (visit, priority[word - 3], station)
                )
                (paid if word < 3 else heard).append(event)
    assert Counter(paid) == Counter(heard)
    assert all(u in peers(v) and v in peers(u) for _, u, v in heard)
    return paid, heard


def check(raw, originals):
    outcomes = {}
    for sense in (-1, 1):
        for arm, clock in C.items():
            assert {P[0], P[-1]} == set(P).intersection(clock)
            for reverse in (0, 1):
                labels = ["direct", "return"]
                if arm == "matched" and not reverse:
                    labels += [
                        "direct/0",
                        "return/0",
                        "miss/0",
                        "miss/1",
                        "none/1",
                        "none/0",
                    ]
                for label in labels:
                    source, ref = label.split("/") if "/" in label else (label, "1")
                    row = raw[f"{sense}/{arm}/{reverse}/{source}/{ref}"]
                    paid, heard = unpack(row)
                    prefix = (
                        [(J, X), (X, J)]
                        if source == "return"
                        else [(J, X)]
                        if source == "miss"
                        else []
                    )
                    branches = []
                    if source in ("direct", "return"):
                        branches.append(P)
                        if ref == "1":
                            branches.append(clock)
                    elif ref == "1":
                        branches.append(P)
                    expected = prefix + [
                        e for path in branches for e in zip(path, path[1:])
                    ]
                    assert Counter((u, v) for _, u, v in paid) == Counter(expected)
                    original = originals[
                        f"{sense}/" + ("diverted" if source == "miss" else "caught")
                    ]
                    assert set(original).isdisjoint(map(str, set(P) | set(clock)))
                    for k in (J, X):
                        prefix_words = bytes.fromhex(original.get(str(k), ""))
                        before = bytes.fromhex(row["before_reference"][str(k)])
                        assert before.startswith(prefix_words)
                        issued = [w for w in before[len(prefix_words) :] if w < 3]
                        taken = [w for w in before[len(prefix_words) :] if w >= 3]
                        assert [peers(k)[w] for w in issued] == [
                            v for u, v in prefix if u == k
                        ]
                        assert len(taken) == sum(v == k for u, v in prefix)
                    launch = [(visit, v) for visit, u, v in paid if u == J and v != X]
                    receipts = [(visit, u) for visit, u, v in heard if v == REC]
                    assert [v for _, v in launch] == [p[1] for p in branches]
                    assert len(set(v for v, _ in launch)) <= 1
                    for path in branches:
                        dates = [
                            next(t for t, a, b in paid if (a, b) == e)
                            for e in zip(path, path[1:])
                        ]
                        assert all(a < b for a, b in zip(dates, dates[1:]))
                    if len(branches) == 2:
                        order = [u for _, u in receipts]
                        if arm == "short":
                            assert (
                                order == [clock[-2], P[-2]]
                                and receipts[0][0] < receipts[1][0]
                            )
                        elif arm == "long":
                            assert (
                                order == [P[-2], clock[-2]]
                                and receipts[0][0] < receipts[1][0]
                            )
                        else:
                            assert receipts[0][0] == receipts[1][0]
                            assert order == [
                                u
                                for u in row["charts"][str(REC)][1]
                                if u in (P[-2], clock[-2])
                            ]
                        outcomes[sense, arm, reverse, source] = order
    assert len(raw) == 36
    for sense in (-1, 1):
        for arm in C:
            direct0 = raw[f"{sense}/{arm}/0/direct/1"]["charts"]
            direct1 = raw[f"{sense}/{arm}/1/direct/1"]["charts"]
            assert direct0.keys() == direct1.keys()
            for station, (near, incoming) in direct0.items():
                assert direct1[station] == [
                    near,
                    incoming[::-1] if int(station) == REC else incoming,
                ]
            for reverse in (0, 1):
                direct = raw[f"{sense}/{arm}/{reverse}/direct/1"]["charts"]
                returned = raw[f"{sense}/{arm}/{reverse}/return/1"]["charts"]
                assert set(returned) == set(direct) | {str(X)}
                assert all(returned[u] == c for u, c in direct.items())
                assert (
                    outcomes[sense, arm, reverse, "direct"]
                    == outcomes[sense, arm, reverse, "return"]
                )
            o = outcomes[sense, arm, 0, "return"]
            p = outcomes[sense, arm, 1, "return"]
            assert (o == p[::-1]) == (arm == "matched")


def inverse(f, r):
    assert 0 < f < 1 and r >= 1
    return f * f * (r * r - 1) / (r * r - f * f), f * (r + 1) / (r - f)


def kinematics():
    for f in (F(1, 9), F(1, 3), F(2, 3), F(7, 8)):
        for r in (F(1), F(7, 5), F(23, 17), F(4)):
            b, m = inverse(f, r)
            assert 0 <= b < f * f and m * m > b
            assert r * r * (1 - b / f**2) == 1 - b
            # Exact stationary target mass shell after backward elastic return.
            p_times_q = f * (1 - b) / r
            assert (m + 1 - f) ** 2 - ((1 - b) + (f * f - b) + 2 * p_times_q) == m * m
    assert inverse(F(1, 3), F(7, 5)) == (F(3, 52), F(3, 4))
    assert F(15, 7) > F(7, 5) ** 2
    # Fractional timing tolerance in units of one calibrated guide contact.
    for delta, excluded in ((F(259, 1000), True), (F(260, 1000), False)):
        assert (((14 + delta) / (10 - delta)) ** 2 < F(15, 7)) == excluded


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    raw = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    originals = json.loads(
        gzip.decompress((HERE.parent / "books.json.gz").read_bytes())
    )["preparations"]
    check(raw, originals)
    kinematics()
    print(
        "36 optical races and controls verified, including both senses and both inlet priorities."
    )
    print("Conditional on f=1/3 and calibrated R<=7/5: μ²/E²<=3/52 and 3/4<=M/E<=1.")
