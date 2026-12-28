"""Acquire only supplemental apertures on the published unblocked six-mouth guide."""

from itertools import combinations, product
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from angular_aperture import acquire as guide  # noqa: E402


def mask(indices):
    return sum(1 << j for j in indices)


def acquire(radius, legacy=None):
    original = {mask(v) for v in guide.MASKS.values()}
    required = {mask(s) for n in (1, 2) for s in combinations(range(6), n)} | {
        mask((0, 1, 2, 5))
    }
    extra = sorted(required - original)
    assert len(extra) == 19
    out = {}
    for m in extra:
        opened = tuple(i for i in range(6) if m & (1 << i))
        guide.MASKS["_supplement"] = opened
        try:
            for j, t in product(range(6), (-1, 1)):
                name = f"{j}/{t}/{m}"
                if m == 20 and legacy is not None:
                    out[name] = legacy[f"{j}/{t}/released"]
                else:
                    out[name] = guide.run(radius, j, t, "_supplement", True)
            out[f"dark/{m}"] = guide.run(radius, 0, 1, "_supplement", False)
        finally:
            del guide.MASKS["_supplement"]
    return out


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record"}:
        raise SystemExit(
            "Run with assertions enabled. --record creates a missing archive."
        )
    previous = HERE.parent / "books.json.gz"
    legacy = None
    if "--record" in sys.argv and previous.is_file():
        with gzip.open(previous, "rt") as f:
            legacy = json.load(f)["books"]

    # JSON normalizes the legacy string and newly acquired integer station keys.
    def encode(radius):
        return json.dumps(
            acquire(radius, legacy), sort_keys=True, separators=(",", ":")
        ).encode()

    raw = encode(15)
    assert raw == encode(16)
    path = HERE / "books.json.gz"
    if "--record" in sys.argv and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    # Compare dictionaries: numeric and textual station keys have different sort orders.
    assert json.loads(gzip.decompress(path.read_bytes())) == json.loads(raw)
    print(
        "19 supplemental settings matched on both collars, including 228 launches and 19 dark controls."
    )
