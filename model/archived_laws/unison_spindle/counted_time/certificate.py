"""An integer certificate for the active commitment order on delivered L2 records."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import numpy as np
from scipy.sparse.csgraph import shortest_path
from ...unison_loom import journal_range

HERE = Path(__file__).parent
KEYS = ("L2-6093", "L2-7093", "L2-8093", "L2-9093")
# Coefficients multiply inequalities at different window starts. They are
# neither event weights nor a calibration. Only the integer check matters.
HALF = (200, 200, 200, 200, 200, 291, 374, 344, 343, 291, 393, 401, 372)
STARTS = HALF + HALF[-2::-1]
K = 8
LENGTH = len(STARTS) + 2 * K
GAIN = Fraction(81, 17)


def read(root, key, row):
    folder = root / "records" / key
    if set(row["files"]) != {"home.json", "versions.npz", "pass.npz"}:
        raise ValueError("incomplete manifest")
    for name, pin in row["files"].items():
        if sha256((folder / name).read_bytes()).hexdigest() != pin:
            raise ValueError(f"{key}: {name}")
    info, tape, signs, receipts = journal_range.receive(folder)
    if receipts != row["receipts"] or [r["receiver"] for r in receipts] != [0, 319]:
        raise ValueError("receiver mismatch")
    writes = info["passes"]
    if writes != row["writes"] or writes < LENGTH or signs.shape != (writes, 320):
        raise ValueError("need a complete L2 window")
    digest = receipts[0]["active_sha256"]
    if receipts[1]["active_sha256"] != digest:
        raise ValueError("different active records")
    parents, _, _ = journal_range.active_chain(info, tape, signs, digest)
    return parents, dict(writes=writes, active=digest)


def masks(parents):
    """Count eligible centres at each offset from the tips."""
    n = len(parents)
    g = np.zeros((n, n), dtype=bool)
    g[parents, np.arange(n)[:, None]] = True
    if (
        not g.diagonal().all()
        or not np.array_equal(g, g.T)
        or not np.all(g.sum(1) == 4)
    ):
        raise ValueError("requires reciprocal imports and self-retention")
    d = shortest_path(g, unweighted=True)
    if not np.all(np.isfinite(d)):
        raise ValueError("disconnected imports")
    # Open diamonds. A tip never counts itself.
    balls = np.array([(d <= t).sum(axis=0) for t in range(K + 1)])
    balls[0] = 0

    def profile(k):
        offset = np.arange(k + 1)
        return balls[np.minimum(offset, k - offset)]

    whole, short = profile(2 * K), profile(K)
    parts = np.zeros_like(whole)
    parts[: K + 1] += short
    parts[K:] += short
    return whole, parts, short


def total(profile):
    return np.array([np.convolve(STARTS, homes) for homes in profile.T])


def certify(parents):
    whole, parts, short = masks(parents)
    h, j = total(whole), total(parts)
    if np.any(j[:, 1:-1] <= 0) or np.any(h[j == 0]):
        raise ValueError("uncovered event")
    # Exact with Python integers. The convolution sums fewer than 25
    # products bounded by 401 * 320 for the specified 320 homes.
    ceiling = max(Fraction(int(a), int(b)) for a, b in zip(h.flat, j.flat) if b)
    if ceiling * 7 >= GAIN * 5:
        raise ValueError("no exclusion at one sixth")
    # A single common cubic scale witnesses the nonempty control.
    spans = {}
    for width, table, expected in [(K, short, 84), (2 * K, whole, 672)]:
        values = table.sum(axis=0)
        if np.any(6 * abs(values - expected) > expected):
            raise ValueError("cubic control failed")
        spans[str(width)] = [int(values.min()), int(values.max())]
    return dict(
        centres=len(parents),
        starts=len(STARTS),
        covered=int(np.count_nonzero(j)),
        maximum=str(ceiling),
        margin=5 * GAIN.numerator * ceiling.denominator
        - 7 * GAIN.denominator * ceiling.numerator,
        relative_error_at_least=str((GAIN - ceiling) / (GAIN + ceiling)),
        equal_halves_at_least=str((8 - ceiling) / (8 + ceiling)),
        outside_parent_at_least={
            "equal_exact": str(1 - ceiling / 8),
            "equal_one_sixth": str(1 - ceiling * 7 / 40),
            "variable_exact": str(1 - ceiling / GAIN),
            "variable_one_sixth": str(1 - ceiling * 7 / (5 * GAIN)),
        },
        counts=spans,
    )


def deliveries():
    result = {}
    first = None
    for law in ("unison_spindle", "unison_loom"):
        root = HERE.parents[1] / law
        source = (root / "manifest.json").read_bytes()
        manifest = json.loads(source)
        rows = {}
        for key in KEYS:
            parents, rows[key] = read(root, key, manifest[key])
            if first is None:
                first = parents
            elif not np.array_equal(first, parents):
                raise ValueError("recompute for different imports")
        result[law] = dict(manifest=sha256(source).hexdigest(), records=rows)
    return first, result


def report():
    first, result = deliveries()
    result["certificate"] = certify(first)
    return result


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
