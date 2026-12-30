"""Read the entire exterior history without giving its observers an admission marker."""

from collections import Counter
from functools import lru_cache
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = (33, 65)


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def causal(panel, stream):
    doors, senders, sink = panel["doors"], panel["incoming"], panel["sink"]
    issued, received, sequences = {}, {}, {}
    pred = {}
    for h in panel["sites"]:
        sequence = b"".join(bytes.fromhex(s["words"][str(h)]) for s in stream)
        sequences[h] = sequence
        out, inc = Counter(), Counter()
        for j, w in enumerate(sequence):
            node = h, j
            pred[node] = [(h, j - 1)] if j else []
            if w < 3:
                v = doors[str(h)][w]
                if v != sink:
                    out[v] += 1
                    issued[h, v, out[v]] = node
            else:
                assert 3 <= w < 6
                v = senders[str(h)][w - 3]
                inc[v] += 1
                received[v, h, inc[v]] = node
    assert issued.keys() == received.keys()
    for bond, head in received.items():
        pred[head].append(issued[bond])

    @lru_cache(maxsize=None)
    def ancestors(node):
        seen = set(pred[node])
        for p in pred[node]:
            seen.update(ancestors(p))
        return seen

    exterior = {x for x in pred if x[0] in OUT}
    projected = {
        (a, b) for b in exterior for a in ancestors(b) & exterior if a[0] != b[0]
    }
    return {h: sequences[h] for h in OUT}, projected


def net(journal):
    return sum(int(e["kind"] == "debit") - int(e["kind"] == "credit") for e in journal)


def ordinary(panel, h, words, journal):
    opening, *body = journal
    assert (
        opening["kind"] == "opening"
        and opening["stock"] == 1
        and opening["labels"] == 0
    )
    assert opening["owner"] == [str(h // 2), h % 2] and len(body) == len(words)
    near = panel["doors"][str(h)]
    assert near.count(0) == 1 and near.count(panel["sink"]) == 2
    assert len(words) % 2 == 0
    hand = opening["hand"]
    # Each leaf receives solely from 0, then pays exactly its next cyclic side.
    for k in range(0, len(words), 2):
        assert 3 <= words[k] < 6 and panel["incoming"][str(h)][words[k] - 3] == 0
        assert words[k + 1] == (hand + k // 2) % 3
    for j, (w, e) in enumerate(zip(words, body, strict=True)):
        credit = (j + 2) // 2
        assert e["version"] == j + 1 and e["previous"] == j and e["packetLabels"] == 0
        assert e["clock"]["credit"] == credit and e["clock"]["laps"] == credit // 3
        assert e["kind"] == ("debit" if w < 3 else "credit")
        if w < 3:
            assert e["contact"] == [opening["owner"], w, j // 6 + 1]
            assert (e["peer"] is None) == (near[w] == panel["sink"])
        else:
            side = panel["doors"]["0"].index(h)
            assert e["contact"] == [["0", 0], side, credit]


def main():
    old = load(HERE.parents[1] / "books.json.gz")
    orders = load(HERE.parent / "books.json.gz")
    data = load(HERE / "journals.json.gz")
    assert (
        set(data) == set(orders) == set(old) == {"1477/0", "1477/1", "2026/0", "2026/1"}
    )
    changes = Counter()
    for key, rows in data.items():
        panel = old[key]
        assert len(rows) == len(orders[key]) == panel["period"] == 6
        counts = Counter()
        receipts = []
        for i, pair in enumerate(rows):
            before = panel["sequence"][:i]
            graphs = {}
            for arm in ("early", "late"):
                w, graphs[arm] = causal(panel, before + orders[key][i][arm])
                for h in OUT:
                    journal = pair[arm]["ordinary"][str(h)]
                    ordinary(panel, h, w[h], journal)
                    assert net(journal) == 0
                    for donor in OUT:
                        control = pair[arm][str(donor)][str(h)]
                        assert control[: len(journal)] == journal
                        assert net(control) == int(h == donor)
            receipts.append(
                tuple(
                    pair["late"]["ordinary"][str(h)][-1]["clock"]["credit"] for h in OUT
                )
            )
            for mode in ("ordinary", "33", "65"):
                counts[mode] += int(pair["early"][mode] != pair["late"][mode])
            counts["projected order"] += int(graphs["early"] != graphs["late"])
            counts["cross links"] += len(graphs["late"])
            for arm in ("early", "late"):
                assert pair[arm]["33"] != pair[arm]["65"]
        assert counts == Counter({"cross links": 52 if key.startswith("1477/") else 72})
        assert len(set(receipts)) == (6 if key.startswith("1477/") else 5)
        print(key, dict(counts), "boundary receipt counts", receipts)
        changes.update(counts)
    assert changes == Counter({"cross links": 248})
    print("Across all phases", dict(changes))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
