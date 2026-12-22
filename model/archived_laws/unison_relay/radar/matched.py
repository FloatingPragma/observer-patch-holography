"""Check all sign interventions and the resulting local arrival at observer 9."""

import json

import numpy as np

from ...unison_reply import front, packet
from .. import trace
from ..exchange import remote_score
from . import matched_runs as run, retrace

FORECAST = {"low": [32, 32, 32], "high": [31, 31, 31], "middle": [32, 32, 31]}


def arrival(w, lab, faces):
    """Read 9's own word, and separately demand the continuous reciprocal itinerary."""
    paths = [
        [k for k, a, b, q in trip]
        for story in retrace.stories(w, lab, 26)
        for trip in retrace.retraces(story, faces)
        if trip[0] == (28, 9, 2, 1) and [a for _, a, _, _ in trip] == [9, 2, 1, 0, 1, 2]
    ]
    if not paths:
        return None
    (dates,) = paths
    k = dates[-1] - 1
    if w[k, 9, lab[k, 9] == 2].item() != 52:
        raise ValueError("cross-check failed at 9")
    return dates


def field(arms):
    """Before 26, measure K+V relative to the common-noise neutral source."""
    x = []
    for j, (info, t, h) in enumerate(arms):
        remote_score.verify(info, t, h, -1, j - 1)
        np.testing.assert_allclose(
            abs(t["lo"][0] - t["hi"][0]), np.sqrt(12) * 2 * np.pi, atol=1e-12, rtol=0
        )
        x.append(((t["lo"][25] + t["hi"][25]) / 2, t["rate"][25][:, [0, 2]]))
    base, loops = x[1]
    return [
        float((e - base) @ (e - base) / 12 - 6 / 25 * (v - loops).sum()) for e, v in x
    ]


def evidence(arm, reference, uniform):
    i, t, h = arm
    old, tape, signs = reference
    w = front._words(i)
    np.testing.assert_array_equal(w[:30], front._words(old)[:30])
    for channel in tape:
        np.testing.assert_array_equal(t[channel][:30], tape[channel][:30], strict=True)
    np.testing.assert_array_equal(np.flatnonzero(h[29]), [1, 6])
    held = signs[:30].copy()
    held[29, 1] = h[29, 1]
    np.testing.assert_array_equal(h[:30], held)
    mesh = front.field.layout(i)
    np.testing.assert_array_equal(mesh.pair[1], [0, 1])
    ends = w[29, :, -1] // 3 % 3
    np.testing.assert_array_equal(ends[[0, 1, 2, 5]], [2, 1, 1, 1])
    p = float(trace.probabilities(arm)[29, 1])
    sign = int(h[29, 1])
    if uniform is not None and (uniform < p) != (sign == 1):
        raise ValueError("wrong detector prediction")
    c = float(t["close"][29, 1])
    score = c - (1 + sign) / 2
    visits = t["lab"][30, 1].tolist()
    if not (0 < c < 1 and (visits.index(0) < visits.index(2)) == (score > 0)):
        raise ValueError("wrong appointment comparison")
    return dict(
        threshold=p,
        sign=sign,
        close=c,
        score=score,
        visits=visits,
        draws_through_29=int(np.count_nonzero(h[:29])),
        dates=arrival(w, t["lab"], i["faces"]),
    )


def report():
    arms = dict(run.load())
    receipts = json.loads(run.BOOK.read_bytes())["cases"]
    original = [arms["native-" + str(j)] for j in range(3)]
    # The prepared impulse and all later movements are separate. Before
    # write 31 require identical post-release gains across the three sends.
    gains = [
        front._gains(front.field.layout(i), front._words(i), t["lab"])[25:30]
        for i, t, h in original
    ]
    for g in gains[1:]:
        np.testing.assert_array_equal(g, gains[0])
    rows, by_branch = {}, {}
    forecasts_met = 0
    for key, u, s in run.cases():
        j = s + 1
        row = evidence(arms[key], original[j], u)
        rows[key] = row
        full = receipts[key]["full"]
        if by_branch.setdefault((s, row["sign"]), full) != full:
            raise ValueError("different history for same source and sign")
        if (
            u is not None
            and row["dates"]
            and row["dates"][-1] == FORECAST[key.split("-")[0]][j]
        ):
            forecasts_met += 1
    result = dict(
        receipt=packet.digest(run.BOOK),
        runs=len(rows),
        branches=len(by_branch),
        distinct=len({r["seals"][9]["active_sha256"] for r in receipts.values()}),
        total_writes=sum(r["writes"] for r in receipts.values()),
        local_seals=sum(len(r["seals"]) for r in receipts.values()),
        pre_release_cost=field(original),
        forecasts_met=forecasts_met,
        rows=rows,
    )
    if (
        all(
            r["dates"] and r["dates"][-1] == 31 + int(r["sign"] == 1)
            for r in rows.values()
        )
        and len(by_branch) == 6
    ):
        p = [rows[f"native-{j}"]["threshold"] for j in range(3)]
        result.update(
            mean_labels_after_dispatch=[3 + v for v in p],
            even_shift=(p[0] + p[2]) / 2 - p[1],
            odd_shift=(p[2] - p[0]) / 2,
        )
    return result


if __name__ == "__main__":
    (run.HERE / "matched.json").write_text(json.dumps(report(), indent=1) + "\n")
