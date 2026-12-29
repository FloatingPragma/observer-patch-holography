"""Read both ends of each transfer; doses and addresses index the experiments."""

from collections import Counter, defaultdict
import gzip
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent


def transactions(words, rosters, prefix):
    issues, receipts = defaultdict(list), defaultdict(list)
    loss = 0
    for key, tape in words.items():
        h = int(key)
        doors, incoming = (rosters[key][k] for k in ("doors", "incoming"))
        credit = sum((b & 7) >= 3 for b in bytes.fromhex(prefix.get(key, "")))
        for w in bytes.fromhex(tape):
            op, payload = w & 7, w >> 3
            if op < 3:
                v = doors[op]
                if v is None:
                    loss += 1
                else:
                    issues[h, v].append((payload, credit))
            else:
                credit += 1
                v = incoming[op - 3]
                assert v is not None
                receipts[v, h].append((payload, credit))
    assert issues.keys() == receipts.keys()
    assert all(
        [x for x, _ in seq] == [x for x, _ in receipts[edge]]
        for edge, seq in issues.items()
    )
    return receipts, loss


def check(row, parent):
    interior = set(row["interior"])
    cuts = {tuple(e) for e in row["gates"]}
    exterior = {v for _, v in cuts}
    path = row["path"]
    doors = {int(h): r["doors"] for h, r in row["rosters"].items()}
    assert [path[0], path[-1]] == parent["hubs"] and len(path) == 9
    assert all(v in doors[u] for u, v in zip(path, path[1:]))
    assert interior == set(path) | {v for u in path for v in doors[u]}
    assert cuts == {(h, v) for h in interior for v in doors[h] if v not in interior}
    assert len(interior) == len(cuts) == 20 and len(exterior) == 18
    assert all(u in interior and v not in interior for u, v in cuts)
    assert all(
        set(parent["groups"][i]) | {parent["hubs"][i]} <= interior for i in (0, 1)
    )
    assert all(
        set(row["rosters"][str(v)]["doors"]) & interior
        == {u for u, x in cuts if x == v}
        for v in exterior
    )

    cases = row["cases"]
    assert set(cases) == set(parent["cases"]) == {"00", "01", "10", "11"}
    expected = {f"{v}/{n}" for v in exterior for n in (1, 4)}
    counts = {n: Counter() for n in (1, 4)}
    seen = {n: set() for n in (1, 4)}
    crossing_books = {}
    outside = {}
    for k, case in cases.items():
        orig = parent["cases"][k]
        prefix = case["prefix"]
        assert prefix == {
            h: orig["pre"].get(h, "") + orig["probe"].get(h, "")
            for h in orig["pre"].keys() | orig["probe"].keys()
        }
        assert set(case["shots"]) == expected
        outside[k] = {str(h): prefix.get(str(h), "") for h in exterior}
        for name, shot in case["shots"].items():
            payer, dose = map(int, name.split("/"))
            assert shot == cases["00"]["shots"][name]
            payments, loss = transactions(shot["fresh"], row["rosters"], prefix)
            assert loss == shot["loss"]
            # Translate per-collar incoming slots into actual shared door identities.
            crossing_books[k, name] = {
                edge: seq
                for edge, seq in payments.items()
                if edge in cuts or edge[::-1] in cuts
            }
            if (payer, dose) == (30, 4):
                assert payments[30, 25] == [(0, 2 + int(k[0]))]
                assert payments[25, 30] == [(0, 1)]
                assert prefix.get("30", "") == ""
                # The only two fresh events at 25 are the inbound from 30 and its reply.
                first, second = bytes.fromhex(shot["fresh"]["25"])
                assert row["rosters"]["25"]["incoming"][(first & 7) - 3] == 30
                assert row["rosters"]["25"]["doors"][second & 7] == 30
                # 30's first turn launches the request before it receives any reply.
                head = bytes.fromhex(shot["fresh"]["30"])[:3]
                assert all((b & 7) < 3 for b in head)
                assert 25 in [row["rosters"]["30"]["doors"][b & 7] for b in head]
            if k != "00":
                continue
            inward = {
                (u, v): len(seq) for (v, u), seq in payments.items() if (u, v) in cuts
            }
            outward = {
                (u, v): len(seq) for (u, v), seq in payments.items() if (u, v) in cuts
            }
            same_payer = {edge for edge in inward if edge[1] == payer}
            if dose == 4:
                assert same_payer == {edge for edge in cuts if edge[1] == payer}
            seen[dose].update(inward)
            c = counts[dose]
            c.update(
                shots=1,
                inward=sum(inward.values()),
                outward=sum(outward.values()),
                sink=loss,
                answered=sum(outward.get(e, 0) > 0 for e in same_payer),
                payer_active=bool(same_payer),
            )
    assert len({tuple(sorted(v.items())) for v in outside.values()}) == 1
    for dose in (1, 4):
        counts[dose]["distinct_inlets"] = len(seen[dose])
    return counts, sum(bool(s) for s in outside["00"].values()), crossing_books


def main():
    with gzip.open(HERE / "books.json.gz", "rt") as stream:
        data = json.load(stream)
    with gzip.open(HERE.parent / "books.json.gz", "rt") as stream:
        parent = json.load(stream)
    collars = []
    for width in ("1", "2"):
        counts, prior, books = check(data[width], parent[width])
        collars.append(books)
        print(f"Collar {width}, 18 exterior readers, {prior} with previous payments.")
        for dose, stats in counts.items():
            print(f"  {dose} grants: {dict(stats)}")
    assert collars[0] == collars[1]
    cardinalities = [
        [block.count(k) for k in ("00", "01", "10", "11")]
        for block in parent["1"]["blocks"]
    ]
    assert cardinalities == [[i, 4 - i, 4 - i, i] for i in range(5)]
    for i in (1, 3):
        q = sum(cardinalities[i][::3]) / sum(cardinalities[i])
        slope = math.log((1 - q) / q)
        assert math.isclose(slope, (2 - i) * math.log(3))
        print(
            f"q={q:g}: derivative of measured pair entropy {slope:+.9f} nats per unit q"
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
