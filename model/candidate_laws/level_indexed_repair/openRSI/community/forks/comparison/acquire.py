"""Keep the fourteen homes and change the funding direction or depth."""

from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "price.py"))
DEPTH = {
    37: [60, 63, 58, 53],
    96: [103, 98, 121, 108],
    56: [45, 46, 43, 58],
}
BUYS = {
    37: [
        (140, 40, 30, 154, 107),
        (143, 39, 29, 153, 107),
        (137, 48, 30, 154, 107),
        (139, 40, 33, 154, 107),
        (85, 40, 30, 295, 99),
    ],
    96: [(a, d, c, b) for a, b, c, d in P["OFFERS"][772064]],
    56: [
        (488, 68, 90, 59, 360),
        (491, 67, 89, 58, 360),
        (347, 436, 90, 59, 360),
        (487, 68, 93, 59, 360),
        (470, 68, 90, 106, 359),
    ],
}


def case(root):
    core, _, n, amount = P["CASES"][int(root != 37)]
    return ([root] + [x for x in core if x != root], DEPTH[root], n, amount)


def main(record):
    for u in DEPTH:
        data = P["acquire"]([case(u)], {case(u)[2]: BUYS[u]})
        path = HERE / f"root_{u}.gz"
        if record:
            with path.open("xb") as f:
                f.write(compress(data, compresslevel=6, mtime=0))
        assert data == decompress(path.read_bytes())
        print(u, sha256(data).hexdigest(), flush=True)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit(
            "Enable assertions. Use --record only for initial acquisition."
        )
    main(bool(sys.argv[1:]))
