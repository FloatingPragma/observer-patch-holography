"""Redeem all N or K receipts; withhold one unit at the closing local cut."""

import argparse
from collections import Counter
from ctypes import byref, c_int32
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
N, K = R["N"], R["K"]
TARGETS = {N: 2584, K: 147}


def native():
    acq = run_path(str(HERE / "acquire.py"))
    meter, chart = acq["LAB"]["METER"], acq["P"].chart
    archive = R["load"](HERE / "books.json.gz")
    result = {}

    def spend(bank, warm, paid):
        buyers = {}
        for u, n in TARGETS.items():
            roster = (u, *chart(u))
            faces = {
                v: [
                    chart(v),
                    [
                        bank.names[int(i)]
                        for i in bank.b.priority[bank.ids[v]]
                        if i >= 0
                    ],
                ]
                for v in roster
            }
            i = bank.ids[u]
            previous = len(bytes.fromhex(warm[str(u)]))
            assert len(bytes.fromhex(paid[str(u)])) == n
            assert bank.b.stock[i] == 1 + previous + n and bank.b.debit[i] == 0
            cut = int(bank.b.credit[i])
            trials = {}
            for withhold in (0, 1):
                fork = meter["Lab"](
                    meter["clone"](bank.b, bank.ids, space=n + 12, roster=roster),
                    bank.ids,
                )
                for _ in range(previous + withhold):
                    fork.park(u)
                start = acq["LAB"]["current"](fork)
                fork.command([i] * (n - 1))
                prefix = fork.pages(start)
                mark = acq["LAB"]["current"](fork)
                action = (c_int32 * 1)(i)
                status = int(
                    fork.engine.mounted(
                        byref(fork.view),
                        fork.b.a.sink,
                        fork.b.a.bea,
                        fork.b.front.shape[1],
                        action,
                        1,
                    )
                )
                last = fork.pages(mark)
                replacement = {}
                if withhold:
                    fork.funds(u, 1)
                    fork.command([i])
                    replacement = fork.pages(mark)
                trials[str(withhold)] = dict(
                    parked=previous + withhold,
                    prefix=prefix,
                    status=status,
                    last=last,
                    replacement=replacement,
                )
            buyers[str(u)] = dict(cut=cut, warm=previous, faces=faces, trials=trials)
        return buyers

    for width, priority, reverse in product((3, 5), (0, 1), (0, 1)):
        key = f"{width}/{priority}/{reverse}"

        def test(bank, warm, paid):
            result[key] = spend(bank, warm, paid)

        base = acq["panel"](width, priority, reverse, redemption=test)
        assert json.loads(json.dumps(base)) == archive[key]
    return json.dumps(result, sort_keys=True, separators=(",", ":")).encode()


def bills(words, faces, buyer):
    sent, arrived = Counter(), Counter()
    for name, raw in words.items():
        u = int(name)
        for tag in bytes.fromhex(raw):
            if u == buyer:
                assert tag < 3
                sent[u, faces[u][0][tag]] += 1
            else:
                assert 3 <= tag < 6
                arrived[faces[u][1][tag - 3], u] += 1
    assert sent == arrived
    return sum(sent.values())


def check(data):
    original = R["load"](HERE / "books.json.gz")
    assert set(data) == set(original)
    for key, buyers in data.items():
        width, priority, order = key.split("/")
        assert buyers == data[f"3/{priority}/{order}"]
        assert set(map(int, buyers)) == set(TARGETS)
        for u, n in TARGETS.items():
            record = buyers[str(u)]
            for which, quantity in (("warm", record["warm"]), ("paid", n)):
                target_book = bytes.fromhex(original[key][which][str(u)])
                assert len(target_book) == quantity and all(
                    3 <= x < 6 for x in target_book
                )
            assert record["cut"] == record["warm"] + n
            faces = {int(v): p for v, p in record["faces"].items()}
            assert faces[u] == original[key]["roster"][str(u)]
            keep, hold = (record["trials"][w] for w in ("0", "1"))
            assert (
                keep["parked"] == record["warm"]
                and hold["parked"] == keep["parked"] + 1
            )
            assert (
                hold["prefix"] == keep["prefix"]
                and bills(hold["prefix"], faces, u) == n - 1
            )
            assert keep["status"] == 0 and hold["status"] == 8 and not hold["last"]
            assert (
                keep["last"] == hold["replacement"]
                and bills(keep["last"], faces, u) == 1
            )
            buyer_word = bytes.fromhex(keep["prefix"][str(u)] + keep["last"][str(u)])
            assert all(b == (a + 1) % 3 for a, b in zip(buyer_word, buyer_word[1:]))
            assert not keep["replacement"]
            if key == "3/0/0":
                print(
                    u,
                    "redeemed",
                    n,
                    "jobs; after withholding one, final sale to",
                    faces[u][0][buyer_word[-1]],
                    "requires one new grant.",
                )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native", action="store_true")
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    path = HERE / "redemption.json.gz"
    if args.native or args.record:
        raw = native()
        if args.record:
            with path.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
    check(R["load"](path))


if __name__ == "__main__":
    main()
