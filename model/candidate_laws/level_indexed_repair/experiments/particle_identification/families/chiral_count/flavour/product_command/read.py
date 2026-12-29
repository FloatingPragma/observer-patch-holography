"""Match each native ticket and recover pulse order with two exterior books."""

from collections import Counter
from pathlib import Path
import gzip
import json

HERE = Path(__file__).resolve().parent


def contacts(words, roster):
    sent, received = Counter(), Counter()
    for u, tape in words.items():
        for code in bytes.fromhex(tape):
            assert 0 <= code <= 5
            if code < 3:
                v = roster[u][0][code]
                sent[int(u), v] += 1
            else:
                v = roster[u][1][code - 3]
                received[v, int(u)] += 1
    assert sent == received
    return sent


def pooled(steps, u):
    return b"".join(bytes.fromhex(step.get(str(u), "")) for step in steps)


def check():
    groups = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert len(groups) == 2
    totals = Counter()
    for group in groups:
        roster = group["roster"]
        assert len(group["cases"]) == 7
        assert len({case["target"] for case in group["cases"].values()}) == 6
        for case in group["cases"].values():
            target = case["target"]
            neighbours, incoming = roster[str(target)]
            assert neighbours[2] == case["payer"]
            assert set(case["modes"]) == {"solo", "pair", "local", "last", "blank"}
            local_records = [set() for _ in range(3)]
            for name, row in case["modes"].items():
                before = contacts(row["setup"], roster) + contacts(
                    row["release"], roster
                )
                releases = sum(n for (_, v), n in before.items() if v == target)
                assert releases == int(name in ("solo", "pair", "last"))
                if releases:
                    assert before[neighbours[2], target] == 1
                assert len(row["trials"]) == 3
                edge_counts = []
                for k, trial in enumerate(row["trials"]):
                    steps = trial["steps"]
                    assert len(steps) == 3
                    covered = Counter()
                    filled = name != "blank"
                    for j, step in enumerate(steps):
                        paid = contacts(step, roster)
                        covered.update(paid)
                        sender = neighbours[(k + j) % 3]
                        expected = [3 + incoming.index(sender)]
                        if filled or j:
                            out = j if filled else j - 1
                            expected.append(out)
                            assert paid[target, neighbours[out]] == 1
                        assert bytes.fromhex(step[str(target)]) == bytes(expected)
                        assert paid[sender, target] == 1
                        assert set(u for u, _ in paid) <= {target, sender}
                    edge_counts.append(covered)
                    # Price after the third challenge is confirmed by a separate real payment.
                    assert trial["price"] == 1
                    task = contacts(trial["job"], roster)
                    assert task == {(target, neighbours[0 if filled else 2]): 1}
                    if filled:
                        # Each exterior witness knows whether it received from the target
                        # before making its own enquiry. No cut labels or joint clock needed.
                        witnesses = tuple(pooled(steps, u) for u in neighbours[:2])
                        early = tuple(w[0] >= 3 for w in witnesses)
                        assert all(sum(v >= 3 for v in w) == 1 for w in witnesses)
                        assert early == ((False, False), (True, False), (True, True))[k]
                        local_records[k].add((pooled(steps, target), *witnesses))
                        totals["identified"] += 1
                    else:
                        totals["blank"] += 1
                assert edge_counts[0] == edge_counts[1] == edge_counts[2]
            assert all(len(group) == 1 for group in local_records)
    assert totals == {"identified": 168, "blank": 42}
    print(
        "Two exterior observers decode 168/168 filled trials. All 42 blanks miss the first payment."
    )


if __name__ == "__main__":
    assert __debug__
    check()
