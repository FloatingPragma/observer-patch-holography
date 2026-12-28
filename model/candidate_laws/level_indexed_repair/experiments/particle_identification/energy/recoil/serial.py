"""Compare complete stopped mechanics, independent outputs and a later passive probe."""

from dataclasses import replace
import gzip
from itertools import combinations, product
import json
from pathlib import Path
import sys

import numpy as np
from acquire import HERE, fixture, whole


def run():
    guide, support, hands = fixture(2000)
    ports = guide["ports"]
    mesh = whole.native_map(support)
    local = {u: 2 * mesh.names.index(u // 2) + u % 2 for u in support}
    physical = {j: u for u, j in local.items()}
    index = {x["trap"]: j for j, x in ports.items()}
    hand, stock = mesh.hand.copy(), mesh.stock.copy()
    for u, k in hands.items():
        hand[local[u]] = k
    for u in index:
        stock[local[u]] = 0
    cold = whole.Settlement(replace(mesh, hand=hand, stock=stock)).advance()
    raw = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    report = {}
    for pos in combinations((0, 2, 4), 2):
        for ks in product((0, 1), repeat=2):
            donors = [ports[i]["donors"][k] for i, k in zip(pos, ks)]
            remaining = next(j for j in ports if j not in pos)
            probe = ports[remaining]["donors"][0]
            name = f"{','.join(map(str, pos))}/{''.join(map(str, ks))}"
            actual = raw["arms"][f"same/{name}"]
            banks, results = {}, {}
            for schedule in ("joint", "serial01", "serial10"):
                b = whole.reserve(cold, [local[x] for x in [*donors, probe]])
                arrivals = []
                sequence = (
                    [donors]
                    if schedule == "joint"
                    else [
                        [d]
                        for d in (
                            donors if schedule == "serial01" else reversed(donors)
                        )
                    ]
                )
                for admitted in sequence:
                    before = b.stock.copy()
                    whole.advance_reserved(b, [local[x] for x in admitted])
                    assert b.settled and b.stock[mesh.sink] == 0
                    gains = [u for u in index if b.stock[local[u]] > before[local[u]]]
                    assert len(gains) == len(admitted)
                    if len(admitted) == 1:
                        assert gains == [ports[pos[donors.index(admitted[0])]]["trap"]]
                    arrivals.append(gains)
                pages = {
                    str(physical[int(j)]): b.words(j).tobytes().hex()
                    for j in np.flatnonzero(b.credit + b.debit)
                }
                if schedule == "joint":
                    assert pages == actual["pages"]
                results[schedule] = dict(captures=arrivals, pages=pages)
                banks[schedule] = b
            common = banks["joint"]
            for name2, b in list(banks.items())[1:]:
                for field in ("stock", "hand", "mask", "sent", "credit", "debit"):
                    assert np.array_equal(getattr(b, field), getattr(common, field)), (
                        field
                    )
                assert b.progress[0] % 2 == common.progress[0] % 2
                before = results["joint"]["pages"]
                after = results[name2]["pages"]
                changed = [
                    int(u)
                    for u in before.keys() | after.keys()
                    if before.get(u) != after.get(u)
                ]
                assert changed
                results[name2]["differentEarlierBooks"] = sorted(changed)
            third = []
            for b in banks.values():
                cut = whole.snapshot(b)
                whole.advance_reserved(b, [local[probe]])
                assert (
                    b.settled
                    and b.stock[mesh.sink] == 0
                    and all(b.stock[local[u]] == 1 for u in index)
                )
                phase = whole.books(b, cut)
                pages = {
                    str(physical[int(j)]): [
                        v["credit"],
                        v["debit"],
                        v["sent"],
                        v["words"],
                    ]
                    for j, v in phase.items()
                }
                assert sum(len(bytes.fromhex(v[-1])) for v in pages.values()) == 10
                third.append(pages)
            assert third[0] == third[1] == third[2]
            report[name] = dict(
                donors=donors, unusedInlet=remaining, arms=results, thirdProbe=third[0]
            )
    return report


if __name__ == "__main__":
    report = run()
    p = HERE / "serial-books.json.gz"
    raw = json.dumps(report, separators=(",", ":")).encode()
    if sys.argv[1:] == ["--write"]:
        p.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert json.loads(gzip.decompress(p.read_bytes())) == json.loads(raw)
    print(
        "Compared",
        len(report),
        "donor pairs in three orders; all third-probe reports coincide.",
    )
    for key, v in report["0,2/00"]["arms"].items():
        print(key, v["captures"], v.get("differentEarlierBooks", []))
