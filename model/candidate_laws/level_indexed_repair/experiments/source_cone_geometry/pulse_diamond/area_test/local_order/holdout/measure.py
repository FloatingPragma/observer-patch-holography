"""Run the enrolled second-receipt comparison on four held Level 202 openings."""

import argparse
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CUT = HERE.parents[4] / "cut_variance"
sys.path.insert(0, str(CUT))
from acquire import Settlement, grants, paid_words, prepare, settle  # noqa: E402

PAIRS = ((0, 3), (2, 9), (4, 13), (6, 1))
MASKS = (2, 3, 6, 7, 10, 11, 14, 15)
FUNDS = [26] * 11 + [144] * 10


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def opening(seed):
    root = Settlement(prepare(202, seed=seed, stock=4, reverse_priority=True)).advance()
    homes = (434, *map(int, root.near[434]))
    assert set(homes) == {434, 371, 381, 503}
    if seed == 1501:
        source = load(CUT / "nested_sources/books-202-1501.json.gz")
        probes = load(CUT / "entropy_volume/material_probe/paired-1501.json.gz")
        assert tuple(map(tuple, source["sourcePairs"])) == PAIRS
    out = {}
    for mask in MASKS:
        k = str(mask)
        source_grants = grants(mask, PAIRS, "location")
        clear = settle(root, source_grants)
        final = settle(clear, FUNDS)
        if seed == 1501:
            assert (
                paid_words(root, clear)
                == source["modes"]["location"]["runs"][k]["words"]
            )
            assert paid_words(clear, final) == probes[k]["11+10"]
        state, words = {}, {}
        for h in homes:
            state[str(h)] = dict(
                credit=int(clear.credit[h]),
                debit=int(clear.debit[h]),
                near=clear.near[h].tolist(),
                priority=clear.priority[h].tolist(),
                sent=clear.sent[h].tolist(),
            )
            words[str(h)] = final.words(h)[len(clear.words(h)) :].tobytes().hex()
        out[k] = dict(sourceGrants=source_grants, state=state, words=words)
    print(f"Opening {seed}: {len(out)} complete preparations", flush=True)
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification requires assertions")
    raw = json.dumps(
        {str(seed): opening(seed) for seed in range(1501, 1506)},
        separators=(",", ":"),
        sort_keys=True,
    ).encode()
    path = HERE / "books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert gzip.decompress(path.read_bytes()) == raw
