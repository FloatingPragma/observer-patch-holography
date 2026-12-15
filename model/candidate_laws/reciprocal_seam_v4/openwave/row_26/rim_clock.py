"""Which rim records belong with a centre's sign? Enumerate the causal choices."""

from pathlib import Path
import json
import numpy as np

from . import guide_entropy as q
from . import guide_balance as g

OUT = Path(__file__).with_suffix(".json")
P = np.eye(7)[[6, 3, 2, 1, 5, 4, 0]]
FORWARD = ("CD", "BF", "AB")
PREPARATIONS = np.stack([(np.eye(7) + np.ones((7, 7))) / 2, *g.directions()])


def apply(steps):
    u = np.eye(7, dtype=complex)
    for edge in steps:
        a, b = map(g.ALL.index, edge)
        u[[a, b]] = (u[[a, b]] + 1j * u[[b, a]]) / (1 + 1j)
    return u


def stops(t, i, j):
    # Number of leaf turns of B and D since their respective last turn with C.
    assert t in [9, 10] and 0 <= i <= 2 and 0 <= j <= 2
    return (9 + i, t, (6 if t == 9 else 10) + j)


def cut(t, i, j):
    b, c, d = stops(t, i, j)
    visit = {"B": b, "C": c, "D": d}
    steps = []
    for n in range(6, max(b, c, d) + 1):
        for edge in g.a.LAYERS[(n - 1) % 4]:
            enabled = {n <= visit[h] for h in edge if h in visit}
            assert len(enabled) == 1
            if enabled == {True}:
                steps.append(edge)
    return apply(steps)


def signs(u):
    rates = q.local(q.word_rates(u @ PREPARATIONS @ u.conj().T), "BCD")
    # Actual probabilities and their slopes have denominator 7*8.
    np.testing.assert_array_equal(8 * rates, np.rint(8 * rates))
    return np.rint(8 * rates).astype(int)


def receipt():
    entries = {}
    for t in (9, 10):
        for i in range(3):
            for j in range(3):
                words = signs(cut(t, i, j))
                entries[f"{t}-{i}{j}"] = dict(
                    BCD=list(stops(t, i, j)),
                    numerators=words.tolist(),
                    entropy_quarters=(-(words[1:, 0] + words[1:, -1]) // 2).tolist(),
                )
    return dict(
        manifest_sha256=g.a.DATA["manifest_sha256"],
        holders=[x["offset"] for x in g.a.DATA["records"]],
        letters=g.ALL,
        layers=g.a.LAYERS,
        denominator=56,
        entropy_unit="ln(5/3)/28",
        rows=["reference", "X/7", "Y/7"],
        order="BCD, --- to +++ with D fastest",
        entries=entries,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
