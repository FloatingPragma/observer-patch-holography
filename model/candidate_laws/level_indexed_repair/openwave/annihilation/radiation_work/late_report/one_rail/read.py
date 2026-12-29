"""Reproduce the paid late query after blank, single and double common-rail inputs."""

import argparse
from collections import Counter, defaultdict
from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
EXCHANGE = HERE.parents[4] / "experiments/particle_identification/photon/exchange"
PACK = HERE / "books.json.gz"
A, B, M, TAG, PAYER, RECEIVER = 1679, 1689, 1676, 1671, 1281, 7296
PAIRS = [3, 5, 9, 17, 6, 10, 18, 12, 20, 24]
ROLES = {"A": A, "B": B}
TRIALS = [
    (rail, n, marks)
    for rail in ROLES
    for n in range(3)
    for marks in ("distinct", "swapped", "no-other-source-label")
]


def seeds(rail, marks):
    labels = {A: 1, B: 2, TAG: 4}
    if marks == "swapped":
        labels[A], labels[B] = 2, 1
    elif marks == "no-other-source-label":
        del labels[B if rail == "A" else A]
    return labels


def sides(books):
    return {u: bytes(w & 7 for w in bytes.fromhex(s)).hex() for u, s in books.items()}


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def acquire(radius):
    late = runpy.run_path(str(HERE.parent / "acquire.py"))
    number = runpy.run_path(str(EXCHANGE / "number/acquire.py"))
    lab = late["LAB"]
    reference = load(EXCHANGE / "number/books.json.gz")["cases"]
    doors, cases = {}, {}
    for rail, n, marks in TRIALS:
        source = ROLES[rail]
        mesh, loc, near = lab["instrument"](radius, "held", 2, rail, "00")
        hand, stock, mask = mesh.hand.copy(), mesh.stock.copy(), mesh.mask.copy() * 0
        for u, m in seeds(rail, marks).items():
            mask[loc[u]] = m
        side = near[source].index(M)
        hand[loc[source]] = (side + (n != 2)) % 3
        if n:
            for v in near[source]:
                if v != M:
                    stock[loc[v]] = 0
        initial = lab["Settlement"](replace(mesh, hand=hand, stock=stock, mask=mask))
        funding = {loc[source]: n + 2} if n else {}
        bank = lab["reserve"](initial, funding)
        lab["advance_reserved"](bank, funding, limit=0)
        number["MOUNT"](bank, [loc[source]] * sum(funding.values()))
        prep = lab["words"](bank, loc, near)
        assert bank.credit[loc[M]] == n and bank.debit[loc[M]] == 0
        bank.advance()
        assert (
            bank.settled
            and bank.stock[mesh.sink] == n
            and bank.credit[loc[RECEIVER]] == 0
        )
        science = lab["words"](bank, loc, near)
        old = reference[f"held/2/{rail}/{n}"]
        assert sides(prep) == old["before"] and sides(science) == old["science"]
        query, page = late["query"](bank, loc, near, science)
        cases[f"{rail}/{n}/{marks}"] = {
            "prep": prep,
            "science": science,
            "query": query,
            "originals": page,
        }
        for u in science.keys() | query.keys():
            doors[u] = near[int(u)]
    return {"doors": doors, "cases": cases}


def walk(doors, books, masks, pages, credits):
    """Match the two ends of every transfer; reconstruct the page sent at that debit."""
    incoming, outgoing = Counter(), Counter()
    wire = {}
    book = {int(u): bytes.fromhex(b) for u, b in books.items()}
    cursor = Counter()
    collectors = []
    # Two consecutive address numbers are the two lanes at one home.
    # Incoming door numbers enumerate only neighbours that can issue payments.
    payers = {u: sorted(v for v in doors[u] if (v // 2) % 257 != 139) for u in book}
    while any(cursor[u] < len(b) for u, b in book.items()):
        progressed = False
        for u, words in book.items():
            i = cursor[u]
            if i == len(words):
                continue
            word = words[i]
            d, label = word & 7, word >> 3
            if d < 3:
                v = doors[u][d]
                assert label == masks[u]
                if v // 2 == 653:
                    assert u in (1301, 1311)
                    collectors.append(u)
                else:
                    outgoing[u, v] += 1
                    wire[u, v, outgoing[u, v]] = label, dict(pages[u])
            else:
                peer = payers[u][d - 3]
                event = peer, u, incoming[peer, u] + 1
                if event not in wire:
                    continue
                payload, previous = wire.pop(event)
                assert payload == label
                incoming[peer, u] += 1
                credits[u] += 1
                union = masks[u] | payload
                if masks[u] != union and union in PAIRS:
                    pages[u].setdefault(union, [u, credits[u]])
                masks[u] = union
                for bits, stamp in previous.items():
                    pages[u].setdefault(bits, stamp)
            cursor[u] += 1
            progressed = True
        assert progressed
    assert not wire and outgoing == incoming
    return incoming, collectors


def verify():
    data = load(PACK)
    doors = {int(u): d for u, d in data["doors"].items()}
    old = load(EXCHANGE / "number/books.json.gz")["cases"]
    overview = {}
    assert set(data["cases"]) == {f"{rail}/{n}/{m}" for rail, n, m in TRIALS}
    for rail, n, marks in TRIALS:
        shot = data["cases"][f"{rail}/{n}/{marks}"]
        original = old[f"held/2/{rail}/{n}"]
        assert sides(shot["prep"]) == original["before"]
        assert sides(shot["science"]) == original["science"]
        source = ROLES[rail]
        old_masks = Counter(seeds(rail, marks))
        prep, absorbed = walk(
            doors, shot["prep"], old_masks, defaultdict(dict), Counter()
        )
        assert not absorbed and prep[source, M] == n
        assert all(u == source for u, _ in prep) and sum(prep.values()) == (
            n + 2 if n else 0
        )
        masks, pages, ticks = Counter(seeds(rail, marks)), defaultdict(dict), Counter()
        science, absorbed = walk(doors, shot["science"], masks, pages, ticks)
        assert sorted(absorbed) == [[], [1311], [1301, 1311]][n]
        assert str(RECEIVER) not in shot["science"] and ticks[RECEIVER] == 0
        query, further = walk(doors, shot["query"], masks, pages, ticks)
        assert not further and all(u == PAYER for u, _ in query)
        assert sum(query.values()) == 3 and query[PAYER, RECEIVER] == 1
        assert (
            len(bytes.fromhex(shot["query"][str(RECEIVER)])) == 1
            and ticks[RECEIVER] == 1
        )
        received = [
            [k, *pages[RECEIVER][pair]]
            for k, pair in enumerate(PAIRS)
            if pair in pages[RECEIVER]
        ]
        assert received == shot["originals"]
        if rail == "B" and n == 2:
            assert science[A, M] == 2, "Check both payments by the unfunded A site"
            if marks == "no-other-source-label":
                assert masks[RECEIVER] == 6 and dict(pages[RECEIVER]) == {
                    6: [RECEIVER, 1]
                }
            else:
                assert masks[RECEIVER] == 7 and dict(pages[RECEIVER]) == {3: [1666, 4]}
        else:
            assert masks[RECEIVER] == 0 and not pages[RECEIVER]
        overview[rail, n, marks] = (masks[RECEIVER], received)
    return overview


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--acquire", action="store_true")
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__ or (args.record and not args.acquire):
        cli.error("Enable assertions; --record requires --acquire.")
    if args.acquire:
        records = acquire(12)
        assert records == acquire(13)
        raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
        if args.record:
            with PACK.open("xb") as stream:
                stream.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(PACK.read_bytes()) == raw
    summary = verify()
    print(f"Matched {len(summary)} paid queries and every native retained page.")
    for key in [
        ("A", 2, "distinct"),
        ("B", 2, "distinct"),
        ("B", 2, "no-other-source-label"),
    ]:
        print(key, summary[key])
