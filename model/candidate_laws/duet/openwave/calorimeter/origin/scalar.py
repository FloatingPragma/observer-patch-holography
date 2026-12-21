"""Two equal static work totals with opposite adjacent potential directions."""

from fractions import Fraction as F
from functools import cache
import gzip
from hashlib import sha256
import json
import numpy as np

from .audit import (
    DIV,
    FACE,
    HERE,
    HOMES,
    P,
    W,
    flow,
    potentials,
    release,
    save,
    unstable,
)
from .launch import SEED, observer, one, score

ARCHIVE = HERE / "scalar.json.gz"
ADJ_FACES = 5 * np.eye(12, dtype=int) - FACE.T @ FACE
assert np.array_equal(
    abs(ADJ_FACES), np.array([[int(len(x & y) == 2) for x in HOMES] for y in HOMES])
)
VISIBLE = {
    i for j in range(12) if HOMES[j] & {4, 7} for i in np.flatnonzero(FACE[:, j])
}


@cache
def orientations():
    signs = np.zeros(12, dtype=int)
    signs[0] = 1
    for _ in range(12):
        for i in np.flatnonzero(signs):
            for j in np.flatnonzero(ADJ_FACES[i]):
                signs[j] = signs[i] * ADJ_FACES[i, j]
    assert np.array_equal(ADJ_FACES * np.outer(signs, signs), abs(ADJ_FACES))
    return signs


def measures(e2, f):
    t = f * orientations()
    g = 3 * t + t @ abs(ADJ_FACES)
    assert np.array_equal(g * orientations(), 3 * f + f @ ADJ_FACES)
    a, b = int(f @ f), int(g @ g)
    return dict(
        raw=int(e2),
        face_square=a,
        shifted_square=b,
        corrected=str(e2 - F(16 * a + b, 120)),
    )


def definition(s):
    paths = (W, (9, 19), (15, 6), (10, 11)[::s], (14, 13)[::s])
    base = sum(map(flow, paths))
    carry = base + flow(P)
    assert not unstable(base) and unstable(carry) == (0, 10)
    queries = {}
    for x, y in ((7, 17), (7, 16), (8, 7), (8, 18)):
        v = potentials(x, y)
        queries[f"{x}-{y}"] = str(sum(t * int(d) for t, d in zip(v, DIV @ base)))
    stages = {}
    for label, current in (
        ("before", base),
        ("carry", carry),
        ("after", release(carry, 0)),
        ("alternate", release(carry, 10)),
    ):
        assert label == "carry" or not unstable(current)
        routes = paths if label == "before" else paths + (P,)
        v = [sum(z) for z in zip(*(potentials(u[0], u[-1]) for u in routes))]
        d = DIV @ current
        value = sum(t * int(u) for t, u in zip(v, d))
        f = current @ FACE
        reading = measures(int(current @ current), f)
        assert F(reading["corrected"]) == value
        stages[label] = dict(
            measures=reading, f=f.tolist(), visible=current[sorted(VISIBLE)].tolist()
        )
    return dict(queries=queries, stages=stages)


def panel(rows, cancelled=5):
    report = {}
    for label in ("before", "after"):
        # Each face question supplies all signed edge readings on its boundary.
        f = np.zeros(12, dtype=int)
        questions = [
            r
            for r in reversed(rows)
            if r["stage"] == label and r["outcome"] == "stable"
        ]
        assert sorted(q["index"] for q in questions) == list(range(12))
        for q in questions:
            j = q["index"]
            c = FACE[:, j]
            f[j] = np.array(q["after"]["electric"]) @ c[c != 0]
        # Pick up the local prices from the quiet survey, one per participant.
        loss = 0
        for h in range(20):
            tape = observer(rows, h)
            prices = {
                r["after"]["reserve2"][r["homes"].index(h)]
                for r in tape
                if r["stage"] == label
            }
            assert len(prices) == 1
            loss += (
                tape[0]["before"]["reserve2"][tape[0]["homes"].index(h)] - prices.pop()
            )
        assert loss % 2 == 0
        report[label] = dict(
            f=f.tolist(), measures=measures(loss // 2 + 2 * cancelled, f)
        )
    return report


def collect():
    trials = {}
    for s in (-1, 1):
        trial = one(s, s, 11)
        trials[str(s)] = trial
    raw = json.dumps(trials, separators=(",", ":"), default=lambda x: x.item()).encode()
    if ARCHIVE.exists():
        assert gzip.decompress(ARCHIVE.read_bytes()) == raw
    else:
        ARCHIVE.write_bytes(gzip.compress(raw, mtime=0))
    arms = {}
    tapes = {}
    for key, rows in json.loads(raw).items():
        s = int(key)
        claim = definition(s)
        data = panel(rows)
        for tag, reading in data.items():
            for k, v in reading.items():
                assert claim["stages"][tag][k] == v
        for h in (4, 7):
            tape = [
                r
                for r in observer(rows, h)
                if r["stage"] not in ("fund", "approach", "read", "complete")
            ]
            assert tapes.setdefault(h, tape) == tape
        result = score(rows, 11)
        assert result["moved"] == (s == 1)
        arms[key] = dict(**claim, close=result)
    for stage, one_arm in arms["1"]["stages"].items():
        other = arms["-1"]["stages"][stage]
        assert one_arm["visible"] == other["visible"]
        assert one_arm["measures"] == other["measures"]
        assert [
            j for j, (x, y) in enumerate(zip(one_arm["f"], other["f"])) if x != y
        ] == [4, 8]
    assert arms["1"]["queries"]["7-17"] == "1/15"
    assert arms["-1"]["queries"]["7-17"] == "-1/30"
    return dict(
        seed=SEED,
        hash=sha256(raw).hexdigest(),
        matched_questions={h: len(t) for h, t in tapes.items()},
        arms=arms,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python without -O")
    data = collect()
    save(HERE / "scalar.json", data)
    print(data["hash"], data["matched_questions"])
    for arm in data["arms"].values():
        print(arm["queries"], arm["close"])
