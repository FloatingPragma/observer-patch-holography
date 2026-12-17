"""Fresh terminal charge questions on the registered outward release."""

import json
from hashlib import sha256
from pathlib import Path

import numpy as np

from . import rank_meeting as m

o = m.o
STOPS = (0, 1, 2, 3, 4, 7, 8, 32, 128)
ROWS = ["any_triple", "first_triple", "two_fours", "three_pairs", "union", "all"]


def events(words):
    x = np.nonzero(words == 1)[1].reshape(len(words), 6)
    spans = x[:, 2:] - x[:, :-2]
    hits = np.stack(
        [
            (spans == 2).any(1),
            spans[:, 0] == 2,
            (spans[:, [0, 3]] <= 3).all(1),
            (x[:, 1::2] - x[:, ::2] <= 2).all(1),
        ]
    )
    return np.vstack([hits, hits.any(0), hits.all(0)])


def divisions(words):
    """Four possible spare seats. On every success the spare is weak."""
    positive = words == 1
    return np.stack(
        [
            (np.delete(positive, spare, axis=1).reshape(-1, 3, 3).sum(2) == 2).all(1)
            for spare in (0, 3, 6, 9)
        ]
    )


def report():
    raw = (o.c.profile.HERE / "profile.json").read_bytes()
    ref = json.loads(raw)
    assert ref["manifest"] == o.c.guide.stream.PIN
    assert sha256(o.c.profile.ARCHIVE.read_bytes()).hexdigest() == ref["guide_sha256"]
    layers = o.schedule()
    g = o.c.profile.source.guide(False)
    x = np.column_stack([m.starts(g, ref, "N", 4), m.starts(g, ref, "P", 5)])
    tests = events(g.data[0]).astype(float)
    grouped = divisions(g.data[0]).any(0)
    frame = o.c.embedding(g)
    pairs = o.c.WORDS[:, ::2] == o.c.WORDS[:, 1::2]
    repeated = frame[pairs.all(1)]

    def groups(v):
        y = v.reshape(-1, 5, v.shape[1])[grouped]
        return np.stack(
            [(abs(y) ** 2).sum((0, 1)), (abs(repeated @ y) ** 2).sum((0, 1))]
        )

    full = [g.layer(row) for row in layers]
    waiting = groups(g.layer((7, 1)) @ (full[0] @ x[:, 1::2]))
    rates, fifth = [], []
    for t in range(STOPS[-1] + 1):
        if t:
            x = full[(t - 1) % 4] @ x
        prob = (abs(x.reshape(-1, 5, 4)) ** 2).sum(1)
        assert np.max(abs(prob.sum(0) - 1)) < 1e-10
        rates.append(tests @ prob)
        fifth.append(groups(x))

    # Separate sharp layout immediately before C. Both outcomes on link 4
    # miss every condition unless the positive on 9 hops to 8.
    layout = (1, 1, 4, 1, 1, 5, 1, 4, 5, 1)
    (index,) = np.flatnonzero((g.data[0] == layout).all(1))
    y = np.zeros_like(x[:, 0])
    y.reshape(-1, 5)[index] = g.det

    def score(v):
        return o.c.profile.record(tests @ (abs(v.reshape(-1, 5)) ** 2).sum(1))

    return {
        "manifest": ref["manifest"],
        "guide_sha256": ref["guide_sha256"],
        "profile_sha256": sha256(raw).hexdigest(),
        "homes": o.c.guide.PATH,
        "layers": layers,
        "unit": o.UNIT,
        "columns": ["N_line", "N_split", "P_line", "P_split"],
        "rows": ROWS,
        "stops": {str(t): o.c.profile.record(rates[t]) for t in STOPS},
        "uniform_1_128": o.c.profile.record(np.mean(rates[1:], axis=0)),
        "candidate_groups": {
            "rows": ["three_groups", "three_groups_distinct_pairs"],
            "stops": {str(t): o.c.profile.record(fifth[t]) for t in STOPS},
            "uniform_1_128": o.c.profile.record(np.mean(fifth[1:], axis=0)),
            "split_wait_5_at_2": o.c.profile.record(waiting),
        },
        "separate_C": {
            "layout": layout,
            "before": score(y),
            "full": score(full[2] @ y),
            "wait_8": score(g.layer((4, 0)) @ y),
        },
    }


if __name__ == "__main__":
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(report(), indent=2) + "\n"
    )
