"""Settle and fund the two clock owners on full screens and a held bounded opening."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from acquire_beams import (  # noqa: E402
    Settlement,
    advance_reserved,
    checkpoint,
    grants,
    prepare,
    reserve,
    settle,
    since,
)  # noqa: E402

sys.path.insert(0, str(HERE.parent))
from source_records import source_archive  # noqa: E402

N = 128


def find_rim(working):
    def visit(path):
        if len(path) == 6:
            if path[0] not in working[path[-1]]:
                return None
            rim = set(path)
            outside = []
            for i, h in enumerate(path):
                links = set(working[h])
                if len(links & rim) != 2:
                    return None
                (g,) = links - rim
                if g not in working or g in outside:
                    return None
                outside.append(g)
            return path
        for v in sorted(working[path[-1]]):
            if v in working and v > path[0] and v not in path:
                result = visit([*path, v])
                if result is not None:
                    return result
        return None

    for h in sorted(working):
        result = visit([h])
        if result is not None:
            return result
    raise ValueError("The screen has no eligible six-home ring")


def acquire():
    result = {}
    for level in (3, 4, 202):
        opening = prepare(level, seed=1503, stock=4, reverse_priority=True)
        base = Settlement(opening).advance()
        if level == 202:
            cold = settle(
                base, grants(0, ((0, 3), (2, 9), (4, 13), (6, 1)), "location")
            )
            assert (
                since(cold, checkpoint(base))
                == source_archive(1503)["modes"]["location"]["runs"]["0"]["words"]
            )
        else:
            cold = base
        sites = {
            int(i): dict(
                near=cold.near[i].tolist(),
                priority=cold.a.priority[i].tolist(),
                credit=int(cold.credit[i]),
                debit=int(cold.debit[i]),
                sent=cold.sent[i].tolist(),
                hand=int(cold.hand[i]),
            )
            for i in range(cold.a.sink)
            if cold.a.active[i]
        }
        working = {h: v["near"] for h, v in sites.items()}
        rim = [13, 4, 15, 30, 47, 26] if level == 202 else find_rim(working)
        assert all(rim[(i + 1) % 6] in working[h] for i, h in enumerate(rim))
        trials = {}
        a, b = rim[0], rim[4]
        for label, order in (("ab", (a, b)), ("ba", (b, a))):
            bank = reserve(cold, {a: N, b: N})
            blocks = []
            for donor in order:
                for _ in range(2):
                    begin = checkpoint(bank)
                    for _ in range(N // 2):
                        advance_reserved(bank, [donor])
                        assert bank.settled and (bank.stock[bank.a.active] == 1).all()
                    blocks.append(since(bank, begin))
            assert not bank.remaining
            trials[label] = blocks
        result[level] = dict(sites=sites, rim=rim, books=trials)
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "switch-books.json.gz"
    if args.record:
        out.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print(
        "Source-reversed uninterrupted clock trains reproduced on two full screens and one 202 opening."
    )
