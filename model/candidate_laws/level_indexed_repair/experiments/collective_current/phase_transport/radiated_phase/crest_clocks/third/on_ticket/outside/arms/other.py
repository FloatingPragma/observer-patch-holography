"""What sizes of purchase survive when only outside doors or the order changes?"""

from hashlib import sha256
import json
import lzma
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
TEST = run_path(str(HERE / "order.py"))
CALC = run_path(str(HERE / "doses.py"))
LAB = TEST["LAB"]
CUTOFF = CALC["CUTOFF"]


def changes():
    raw = lzma.decompress((HERE / "other.json.xz").read_bytes())
    assert sha256(raw).hexdigest() == "388e0c5fbb8b058073798f81e77052128a8328845394b16d2f11af43ef6797f9"
    original = TEST["load"]()
    for order in ("opposed", "reversed"):
        entry = original[order]
        yield order, 31000, dict(enumerate(entry["trials"][15])), entry["purchases"]
    for seed, rows, purchases in json.loads(raw):
        yield "opposed", seed, dict(enumerate(rows)), purchases


def tails(sites):
    """Lower bound on the ordered gap at and beyond the cutoff."""
    edges = TEST["edges"]()
    g = CALC["inverse"](sites)
    r = CALC["limits"](g, edges)
    bound = CALC["bounds"](sites, g, edges)
    gap = 0
    path = TEST["PATH"]
    for i, (x, y) in enumerate(zip(path, path[1:])):
        e = LAB["EDGE"](x, y)
        if i % 2:
            gap += LAB["floor_root"](r[e] - bound[e] / CUTOFF)
        else:
            gap -= LAB["floor_root"](r[e] + bound[e] / CUTOFF) + 1
    assert gap > 68_000_000
    return gap


def gaps(sites, purchases):
    ready = LAB["next_slots"](sites)
    edges = TEST["edges"]()
    result = {}
    for q, d in CALC["sequential"](sites, ready):
        if q in (96, 192):
            native = TEST["issues"](sites, purchases, q)
            assert all(d[h] == native[h] for h in TEST["RING"])
        work = LAB["prices"](d, edges, q)
        result[q] = -LAB["disagreement"](TEST["PATH"], work)
    return result


def check():
    all_gaps = {}
    for order, seed, sites, purchases in changes():
        TEST["first"](sites, order, 15)
        assert LAB["FLIGHT"]["tickets"]["network"](sites)
        if not all_gaps:
            reference = sites
            print("lower bound above cutoff", tails(sites))
        for h in TEST["RING"]:
            assert sites[h][0] == reference[h][0]
            if order == "opposed":
                assert sites[h][1] == reference[h][1]
                assert sites[h][2][:12] == reference[h][2][:12]
        all_gaps[order, seed] = gaps(sites, purchases)
    same = [all_gaps["opposed", seed] for seed in range(31000, 31009)]
    reverse = all_gaps["reversed", 31000]
    live = {q for q in same[0] if all(d[q] <= 0 for d in same)}
    assert live == {10, 16}
    assert reverse[10] == -164964315366 and reverse[16] == -37987848114
    assert same[0][6] < 0 and same[1][6] == 172581218727
    # Retrospective reduction to three of the measured settings.
    assert all(max(same[0][q], same[1][q], -reverse[q]) > 4 for q in range(1, CUTOFF))
    print("survivors before reversal", sorted(live), "after", sorted(q for q in live if reverse[q] >= 0))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
