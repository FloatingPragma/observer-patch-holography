"""Read each returning leg of the paid post-purchase query on both local clocks."""
from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
QUERY = run_path(str(HERE.parent / "common_receipts/read.py"))
GEOMETRY = QUERY["GEOMETRY"]
LEAVES = tuple(GEOMETRY["LEAVES"])


def measure(panel, inquiry):
    spans, local_waits = {}, {}
    for cut in inquiry:
        ports = panel["doors"]["0"]
        incoming = panel["incoming"]["0"]
        centre_credit = 0
        sent = {}
        previous = None
        for op in cut[0]:
            if op < 3:
                sent[ports[op]] = centre_credit
            else:
                peer = incoming[op-3]
                assert peer in sent and peer not in spans
                assert previous is not None and previous < 3 and ports[previous] == peer
                centre_credit += 1
                spans[peer] = centre_credit - sent.pop(peer)
            previous = op
        # Every returning issue is immediately preceded by this leaf's receipt.
        for i, leaf in enumerate(LEAVES, 1):
            doors = panel["doors"][str(leaf)]
            for j, op in enumerate(cut[i]):
                if op < 3 and doors[op] == 0:
                    assert j > 0 and cut[i][j-1] >= 3 and leaf not in local_waits
                    assert panel["incoming"][str(leaf)][cut[i][j-1]-3] == 0
                    local_waits[leaf] = 0
    assert spans == dict.fromkeys(LEAVES, 1) and local_waits == dict.fromkeys(LEAVES, 0)
    return tuple(spans[u] for u in LEAVES)


def main():
    panel = QUERY["PLAN"]["census"]()[0]
    warm = len(QUERY["PLAN"]["F"]["F"]["LAB"]["WARM"])
    drives = QUERY["read_book"](HERE.parent / "common_receipts/books.json.gz")["drives"]
    for name, bank in drives.items():
        original = QUERY["read_book"](HERE.parent / f"{name}-books.json.gz")
        reference = list(GEOMETRY["routes"](panel, original))[warm:]
        shots = list(QUERY["slices"](bank))
        shared = defaultdict(lambda: defaultdict(Counter))
        count = Counter()
        for j, (route, mark, _) in enumerate(reference):
            start = warm + 7*j + 1
            inquiry = tuple(shots[start:start+6])
            assert measure(panel, inquiry) == (1,1,1)
            if mark[0] == 33 and route[0] in (7,65):
                count[mark[1], route[0]] += 1
                shared[mark[1]][route[0]][inquiry] += 1
        print(name, len(reference), "complete three-spoke echo surveys")
        for side in (0,1):
            a, b = shared[side][7], shared[side][65]
            common = set(a) & set(b)
            assert len(common) == 1 and sum(min(a[w],b[w]) for w in common) == 1
            assert sorted((count[side,7], count[side,65])) == [3,51]
            print("33 outlet",side,"source 7/65 exposures",count[side,7],count[side,65],
                  "common complete query words",len(common),
                  "matched pairs",sum(min(a[w],b[w]) for w in common))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
