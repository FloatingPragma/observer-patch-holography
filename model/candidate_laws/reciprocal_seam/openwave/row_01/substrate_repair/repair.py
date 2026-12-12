"""All native stock columns, exact transfer sectors and quiet/strict echoes."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

from model.candidate_laws.reciprocal_seam import electric
from model.experiments.joined_seam.replay import (
    DOUBLE,
    LOADS,
    VACANT,
    WEAK_DOWN,
    WEAK_UP,
    charged_write,
)

HERE = Path(__file__).resolve().parent
PAIRS = tuple(product(range(len(LOADS)), repeat=2))
WRITE = {pair: charged_write(*pair) for pair in PAIRS}
TRIALS = ((VACANT, WEAK_UP), (VACANT, WEAK_DOWN), (VACANT, DOUBLE))
SHARES = (0, 1, F(1, 2), F(1, 4), F(3, 4), F(1, 3), F(2, 3), -1, 2)


def strict(pair):
    return abs(LOADS[pair[0]] - LOADS[pair[1]]) == 2


def table(t):
    return (0, 1, 1, 1, -3 * t, -3 * (1 - t), -3)


def transfer(q, pair, out):
    left, right = (q[b] - q[a] for a, b in zip(pair, out, strict=True))
    if left != -right:
        raise ValueError("Inconsistent readings at opposite ends")
    return left


def columns(q, *, stage):
    """Each column maps a written material word (including collar) to shift and amplitude."""
    result = {}
    for pair, col in WRITE.items():
        if stage or strict(pair):
            result[pair] = {w: (transfer(q, pair, w[2:]), a) for w, a in col.items()}
        else:
            result[pair] = {(None, None, *pair): (0, 1)}
    # Disjoint support plus unit norms checks the full blank Gram matrix.
    words = set()
    for col in result.values():
        assert words.isdisjoint(col)
        assert sum(a**2 for _, a in col.values()) == 1
        words.update(col)
    return result


def visible(cols):
    """Every matrix unit of a sharp-load input, tracing only the link at a fixed opening."""
    blocks = defaultdict(dict)
    for pair, col in cols.items():
        blocks[tuple(LOADS[i] for i in pair)][pair] = col
    return {
        (p, r, w, v): a * b
        for block in blocks.values()
        for p, r in product(block, repeat=2)
        for w, (x, a) in block[p].items()
        for v, (y, b) in block[r].items()
        if x == y
    }


def spectrum(cols):
    return sorted({x for col in cols.values() for x, a in col.values() if a})


def registered():
    native = columns(electric.CHARGE_THIRDS, stage=False)
    for pair in PAIRS:
        for opening in (0, 17):
            actual = electric.repair_terms(*pair, opening)
            assert len(actual) == len(native[pair])
            assert all(t.prior_flux == opening for t in actual)
            assert {
                (*(t.collar or (None, None)), t.left, t.right): (
                    t.flux - opening,
                    t.amplitude,
                )
                for t in actual
            } == native[pair]
    return native


def probe(mode, shift):
    """A signed phase and a surviving private record. No operation acts on stocks."""
    if mode == "idle":
        return 1, None
    if mode == "phase":
        return (-1 if shift == 0 else 1), None
    if mode == "copy":
        return 1, shift
    if mode == "calibrated":
        return (-1 if abs(shift) > F(3, 2) else 1), None
    if mode == "calibrated_and_copy_bit":
        return (-1 if abs(shift) > F(3, 2) else 1), shift == 0
    raise ValueError(mode)


def hit(col, mode):
    """Undo the write and ask if the input blank returns, retaining all hidden outcomes."""
    residual = Counter()
    for shift, a in col.values():
        sign, tag = probe(mode, shift)
        residual[tag] += F(a**2) * sign
    passed = sum(x * x for x in residual.values())
    assert 0 <= passed <= 1
    return passed


def echoes(staged, mode, gate=False):
    def read(pair):
        return hit(staged[pair], "idle" if gate and not strict(pair) else mode)

    p, r, s = (read(pair) for pair in TRIALS)
    assert (p, r, s) == tuple(read(pair[::-1]) for pair in TRIALS)
    if not gate:
        assert s >= max(0, p + r - 1) ** 2
    return [str(v) for v in (p, r, s)]


def experiment(t, baseline):
    q = table(t)
    staged = columns(q, stage=True)
    settled = columns(q, stage=False)
    # The temporary words of every quiet column carry the quiet guard.
    # With no probe their projection and undo give the full identity.
    for pair, col in staged.items():
        assert all(w[1] == LOADS[pair[0]] - LOADS[pair[1]] for w in col)
        assert hit(col, "idle") == 1
        if not strict(pair):
            assert settled[pair] == {(None, None, *pair): (0, 1)}
    phases = echoes(staged, "phase", gate=True)
    # If only the completed comparison writes flux, quiet inputs acquire
    # a common sign that drops out of each return probability.
    assert phases == [str(hit(settled[pair], "phase")) for pair in TRIALS]
    return {
        "upper_share": str(t),
        "staged_shifts": list(map(str, spectrum(staged))),
        "completed_shifts": list(map(str, spectrum(settled))),
        "completed_unread_link_matches_registered": visible(settled) == baseline,
        "common": {
            m: echoes(staged, m)
            for m in ("idle", "phase", "copy", "calibrated", "calibrated_and_copy_bit")
        },
        "strict_only_phase": phases,
    }


def run():
    anchor = (HERE.parent / "original_flag/readings.json").read_bytes()
    source = json.loads(anchor)
    assert (
        source["manifest_sha256"]
        == "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3"
    )
    assert source["contacts"][0]["owners"] == [1, 3]
    assert source["contacts"][0]["loads"] == [2, 0]
    native = registered()
    baseline = visible(native)
    return {
        "source": {
            k: source[k] for k in ("release", "level", "seed", "manifest_sha256")
        },
        "prior_receipt_sha256": sha256(anchor).hexdigest(),
        "contact": source["contacts"][0],
        "columns": len(WRITE),
        "quiet": sum(not strict(p) for p in PAIRS),
        "stage_words": sum(map(len, WRITE.values())),
        "completed_words": sum(map(len, native.values())),
        "sharp_load_matrix_units": sum(
            tuple(LOADS[i] for i in p) == tuple(LOADS[i] for i in r)
            for p, r in product(PAIRS, repeat=2)
        ),
        "hit_order": ["vacancy_U", "vacancy_L", "vacancy_double"],
        "comparisons": [experiment(t, baseline) for t in SHARES],
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
