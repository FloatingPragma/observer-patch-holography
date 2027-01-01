"""One deposit. Both native traversals must produce identical signed local books."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[13]))
from engine import Settlement  # noqa: E402
from opening import prepare  # noqa: E402

SITES = {
    2: [
        0,
        65,
        128,
        97,
        32,
        70,
        69,
        130,
        92,
        83,
        140,
        33,
        96,
        129,
        64,
        71,
        103,
        98,
        100,
        35,
        125,
        7,
    ],
    202: [
        0,
        3,
        8,
        19,
        34,
        10,
        23,
        40,
        38,
        61,
        88,
        5,
        14,
        29,
        48,
        75,
        31,
        50,
        46,
        27,
        71,
        7,
    ],
}


def acquire(level, reverse_priority, deposit=1_340_000):
    ids = SITES[level]
    p = prepare(level, seed=1477, reverse_priority=reverse_priority)
    assert p.active[ids].all()
    sink = (max(*ids, int(p.bea)) // 2 + 1) * 2
    near = np.full((sink + 1, 3), sink, dtype=np.int32)
    priorities = np.full_like(near, -1)
    for u in ids:
        near[u] = [v if v in ids else sink for v in p.near[u]]
        peers = [v for v in p.priority[u] if v in ids]
        priorities[u, : len(peers)] = peers
    active = np.zeros(sink + 1, dtype=bool)
    active[ids] = True
    stock = active.astype(np.int32)
    stock[7] += deposit
    a = replace(
        p,
        names=p.names[: sink // 2],
        sink=sink,
        near=near,
        priority=priorities,
        active=active,
        hand=p.hand[: sink + 1].copy(),
        stock=stock,
        sources=[7],
        mask=np.zeros_like(stock, dtype=np.uint8),
    )

    def release(reverse):
        b = Settlement(a).advance(reverse=reverse)
        assert b.settled and b.stock[sink] == deposit and (b.stock[ids] == 1).all()
        return [b.words(u).tobytes().hex() for u in ids]

    books = release(False)
    assert books == release(True)
    print(level, reverse_priority, len(books[0]) // 2, flush=True)
    return dict(
        ids=ids,
        addresses=[a.address(u) for u in ids],
        level=level,
        reverse_priority=reverse_priority,
        sink=sink,
        near=near[ids].tolist(),
        order=priorities[ids].tolist(),
        first=a.hand[ids].tolist(),
        words=books,
    )


if __name__ == "__main__":
    args = sys.argv[1:]
    if not __debug__ or args not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record only creates a missing archive.")
    rows = [acquire(level, p) for level in SITES for p in (False, True)]
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args:
        with path.open("xb") as f:
            f.write(compress(raw, compresslevel=6, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
