"""Which rotations fit both early charge and sign comparisons in one release?"""

from hashlib import sha256
import json
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext

from ..slice202.turns import intersections


HERE = Path(__file__).parent
iv = MPIntervalContext()
iv.dps = 40


def branches(reports, error, limit):
    """Outer enclosures. Allow independent errors even for the reused first p."""
    noise = iv.mpf([-iv.mpf(error), iv.mpf(error)])
    available = 1
    both = []
    for r in reports:
        p = iv.mpf(r["p"]) + noise
        o = iv.mpf(r["odd"]) + noise
        change = p - r["initial"]
        assert abs(change) > 0 and available > 0
        k = iv.sqrt(1 + ((iv.mpf("0.5") - o) / change) ** 2)
        s = iv.sqrt(abs(change) / available) * k
        assert 0 < s and s < 1
        a = iv.atan2(s, iv.sqrt(1 - s * s))
        seq = []
        j = 0
        while True:
            left = (j * iv.pi + a) / k
            right = ((j + 1) * iv.pi - a) / k
            if left > limit:
                break
            assert (not seq or seq[-1] < left) and left < right
            seq.append(left)
            if right > limit:
                break
            seq.append(right)
            j += 1
        both.append(seq)
        available = 1 - p
    return both


def scan():
    src = (HERE / "origin.json").read_bytes()
    record = json.loads(src)
    measured = {}
    error, limit = "0.0001", 1200
    for name, panel in record["panels"].items():
        a, b = branches(panel["reports"], error, limit)
        pairs = list(intersections(a, b))
        assert iv.pi / 4 in a[0] and iv.pi / 4 in b[0]
        assert a[0] > iv.mpf(".78527") and a[0] < iv.mpf(".78552")
        measured[name] = dict(
            terms=[len(a), len(b)],
            overlaps=len(pairs),
            first=[list(pair) for pair in pairs[:3]],
        )
    return dict(
        source_sha256=sha256(src).hexdigest(),
        manifest_sha256=record["manifest_sha256"],
        error=error,
        limit=limit,
        first_branch_enclosure=[0.78527, 0.78552],
        panels=measured,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Checks required")
    print(json.dumps(scan(), indent=2))
