"""Read the two outgoing modes in a single freely receiving station."""

from collections import Counter
from dataclasses import replace
import gzip
from itertools import product
import json
import sys

import numpy as np
from acquire import HERE, fixture, whole

LEADS = (
    2002,
    1837,
    1848,
    1855,
    1850,
    1845,
    1846,
    1841,
    1888,
    1895,
    1892,
    1917,
    1918,
    1915,
    1898,
)


def run():
    guide, support, setup = fixture(2000)
    ports = guide["ports"]
    middle = len(LEADS) // 2
    receiver = LEADS[middle]
    stems = (LEADS[: middle + 1], tuple(reversed(LEADS[middle:])))
    last = [s[-2] for s in stems]
    (catcher,) = set(whole.chart(receiver)) - set(last)
    support.update([*LEADS, catcher])
    mesh = whole.native_map(support)
    local = {u: 2 * mesh.names.index(u // 2) + u % 2 for u in support}
    physical = {i: u for u, i in local.items()}
    hand, stock = mesh.hand.copy(), mesh.stock.copy()
    for u, k in setup.items():
        hand[local[u]] = k
    for stem in stems:
        for u, v in zip(stem, stem[1:]):
            hand[local[u]] = whole.chart(u).index(v)
    hand[local[receiver]] = whole.chart(receiver).index(catcher)
    stock[[local[receiver], local[catcher], local[ports[4]["trap"]]]] = 0
    initial = whole.Settlement(replace(mesh, hand=hand, stock=stock)).advance()
    original = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    serial = json.loads(gzip.decompress((HERE / "serial-books.json.gz").read_bytes()))
    result = {}
    for zero, two in product((0, 1), repeat=2):
        donor = [ports[j]["donors"][k] for j, k in ((0, zero), (2, two))]
        label = f"0,2/{zero}{two}"
        group = {}
        stamps = {}
        for case, grants in (
            ("joint", [donor]),
            ("serial01", [[donor[0]], [donor[1]]]),
            ("serial10", [[donor[1]], [donor[0]]]),
            ("solo0", [[donor[0]]]),
            ("solo2", [[donor[1]]]),
        ):
            funding = [u for block in grants for u in block]
            b = whole.reserve(initial, [local[u] for u in funding])
            for block in grants:
                whole.advance_reserved(b, [local[u] for u in block])
                assert b.settled and b.stock[mesh.sink] == 0
            pages = {
                str(physical[int(j)]): b.words(j).tobytes().hex()
                for j in np.flatnonzero(b.credit + b.debit)
            }
            if case.startswith("solo"):
                i = int(case[-1])
                k = zero if i == 0 else two
                prior = original["arms"][f"solo/A/{i}/{k}"]["pages"]
            else:
                prior = serial[label]["arms"][case]["pages"]
            for u, page in prior.items():
                if int(u) not in (LEADS[0], LEADS[-1]):
                    assert pages[u] == page, (case, u, page, pages[u], catcher)
                else:
                    assert pages[u].startswith(page)
            directed = []
            for h, text in pages.items():
                u = int(h)
                counts = Counter()
                credit = 0
                for w in bytes.fromhex(text):
                    assert w < 6
                    if w >= 3:
                        credit += 1
                    else:
                        counts[w] += 1
                        directed.append((u, w, counts[w], credit, whole.chart(u)[w]))
            stamps[case] = set(directed)
            words = bytes.fromhex(pages[str(receiver)])
            incoming = [whole.priorities(receiver)[w - 3] for w in words if w >= 3]
            expect = {
                "solo0": [last[0]],
                "solo2": [last[1]],
                "joint": [last[1], last[0]],
                "serial01": last,
                "serial10": [last[1], last[0]],
            }
            assert incoming == expect[case]
            # The known origins through the old exit have a unique continuation
            # through disjoint links carrying no other surplus on the way into R.
            for i, stem in enumerate(stems):
                fired = int(last[i] in incoming)
                for u, v in zip(stem, stem[1:]):
                    assert int(b.sent[local[u], whole.chart(u).index(v)]) == fired
            origins = {
                last[0]: donor[1] if case == "joint" else donor[0],
                last[1]: donor[0] if case == "joint" else donor[1],
            }
            group[case] = dict(
                pages=pages,
                receiverPayers=incoming,
                receiverCredits=list(range(1, len(incoming) + 1)),
                receiverFunding=[origins[s] for s in incoming],
                totalPayments=len(directed),
            )
        assert stamps["joint"] == stamps["serial01"] == stamps["serial10"]
        assert (
            group["joint"]["pages"][str(receiver)]
            == group["serial10"]["pages"][str(receiver)]
        )
        result[label] = group
    return dict(receiver=receiver, thirdSideCatcher=catcher, leads=stems, arms=result)


if __name__ == "__main__":
    result = run()
    p = HERE / "common-books.json.gz"
    raw = json.dumps(result, separators=(",", ":")).encode()
    if sys.argv[1:] == ["--write"]:
        p.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert json.loads(gzip.decompress(p.read_bytes())) == json.loads(raw)
    for case, row in result["arms"]["0,2/00"].items():
        print(case, row["receiverPayers"], row["receiverFunding"], row["totalPayments"])
