"""Hold out each meeting register on the wider physical Level 202 windows."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
physical = run_path(str(HERE / "joint_sphere.py"))
decode = run_path(str(HERE / "gap_transfer.py"))["decode"]
joint = run_path(str(HERE / "joint.py"))


def audit():
    dist = physical["certificate"]()
    digest = sha256()
    results = {}
    with gzip.open(physical["FILE"], "rb") as f:
        for seed, line in zip(physical["SEEDS"], f, strict=True):
            digest.update(line)
            label, _, _, raw = json.loads(line)
            assert label == seed
            assert set(map(int, raw)) == {2 * h + b for h, d in dist.items()
                                          if d <= 37 and h % 257 != 139 for b in (0, 1)}
            books = decode({u: s for u, (s, _) in raw.items()})
            later = decode({u: s + t for u, (s, t) in raw.items()})
            counts = Counter()
            hits = list(joint["score"](books, counts, later))
            results[seed] = counts, hits
            del books, later
    assert digest.hexdigest() == "970471d7bdda72b530f10cb113f041f893826e484b532b98aacdbfb2cd226d9c"
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    for seed, (counts, hits) in audit().items():
        print(seed, dict(counts))
        for hit in hits:
            print(hit)
