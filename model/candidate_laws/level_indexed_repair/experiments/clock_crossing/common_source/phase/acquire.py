"""Acquire whole-sphere last-door tests, with no change to the native service."""

import argparse
from hashlib import sha256
from itertools import combinations_with_replacement
import json
import lzma
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))


def grants(n, neighbours, withheld):
    if withheld:
        for i in range(0, n, 5):
            yield i, i
            yield i, (i+1) % n
        yield (0, 13) if n == 38 else (7, 24)
        return
    yield from ((u,) for u in range(n))
    if n == 38:
        yield from combinations_with_replacement(range(n), 2)
    else:
        for i in range(0, n, 7):
            yield i, i
            yield i, (i+17) % n
    assert max(neighbours) < n
    yield 0, 0, 0
    yield tuple(sorted(neighbours))


def run(level, flip, reverse, withheld):
    opts = dict(level=level, seed=63457+level+2*withheld, placement=1, stock=4,
                reverse_priority=flip)
    a = LAB["prepare"](**opts)
    cold = LAB["Settlement"](a).advance(reverse=reverse)
    n = (38, 158)[level]
    assert a.active[:n].all() and a.active.sum() == n
    assert cold.settled and (cold.stock[:n] == 1).all()
    initial = [cold.words(i).tobytes() for i in range(n)]
    graph = a.near[:n].tolist()
    trials = []
    for buyers in grants(n, graph[0], withheld):
        branch = LAB["reserve"](cold, buyers)
        LAB["advance_reserved"](branch, buyers, reverse=reverse)
        assert not branch.remaining and branch.settled and (branch.stock[:n] == 1).all()
        delta = []
        for i, head in enumerate(initial):
            book = branch.words(i).tobytes()
            assert book.startswith(head)
            delta.append(book[len(head):].hex())
        trials.append(dict(buyers=list(buyers), tape=delta, digest=branch.fingerprint()))
    return dict(law=LAB["VERSION"], options=opts, graph=graph, sink=a.sink,
                names=[a.address(i) for i in range(n)], intake=a.priority[:n].tolist(),
                tape=[word.hex() for word in initial], digest=cold.fingerprint(), trials=trials)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="create archive if absent")
    parser.add_argument("--withheld", action="store_true", help="new two-source readings")
    args = parser.parse_args()
    prefix = "withheld" if args.withheld else "level"
    for level in (0, 1):
        records = []
        for flip in (False, True):
            data = run(level, flip, False, args.withheld)
            assert data == run(level, flip, True, args.withheld)
            records.append(data)
            print(level, flip, len(data["trials"]), flush=True)
        path = HERE / f"{prefix}{level}.json.xz"
        raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
        if args.record and not path.exists():
            with path.open("xb") as out:
                out.write(lzma.compress(raw))
        assert raw == lzma.decompress(path.read_bytes())
        print(sha256(raw).hexdigest(), path.stat().st_size, flush=True)
