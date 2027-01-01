"""Project both interventions onto the same clock constraints as the passive runs."""

from collections import defaultdict
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
Q = run_path(str(HERE / "spacing.py"))
G = Q["G"]


def audit(label, n):
    src = run_path(str(HERE / ("second.py" if label == "pulse" else "split.py")))
    raw = decompress((HERE / (label + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == src["SHA"]
    tab = defaultdict(list)
    for pr, pair, h, first, *rest, words, r in json.loads(raw):
        j = int(first == 19)
        books = tuple(map(bytes.fromhex, words))
        graph = Q["topology"](books, G["D"]["routes"](pr, books))
        bounds = {d: Q["region"](*graph, d) for d in (0, 100, 500)}
        assert Q["accepted"](bounds, j * 3000) == "1111"
        for d, ans in bounds.items():
            tab[j, d].append(ans)
    assert len(tab) == 6
    for (j, d), rows in sorted(tab.items()):
        assert len(rows) == n // 2
        lo, hi, gap = zip(*rows, strict=True)
        bounds = max(lo) + j * 3000, min(hi) + j * 3000, min(gap)
        assert bounds == (
            d,
            3000 - d if label == "split" else 5000 - 3 * d,
            1000 - 2 * d,
        )
        print(label, j, d, bounds)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    audit("pulse", 360)
    audit("split", 80)
