"""Six bidirectional sides, three opposite pairs, no angular input to their test."""

import json
import numpy as np

from ....unison_reply import packet, front
from ... import acquire as ordinary
from .. import read as light, acquire as original
from . import acquire as replica

CYCLE = (23, 2, 1, 18, 10, 11)


def score(archive):
    (_, _, (i, t, h)), *rows = archive.load()
    base = next(
        r
        for arm, _, r in ordinary.load("fit")
        if arm == ("random", 0, 0, archive.SEED, None)
    )
    if i != base[0]:
        raise ValueError("different control")
    for name in t:
        np.testing.assert_array_equal(t[name], base[1][name])
    np.testing.assert_array_equal(h, base[2])
    n, _ = light.placement(i)
    predicted = np.ceil(light.polar(n, light.RHO)[0] / light.SPEED).astype(int)
    arms = []
    changed = []
    writes = len(h)
    for (edge, sign), _, (j, u, g) in rows:
        writes += len(g)
        for name in ("lo", "hi"):
            expected = t[name][0].copy()
            expected[edge] += sign * archive.SHIFT
            np.testing.assert_allclose(u[name][0], expected, atol=1e-14, rtol=0)
        if len(g) < 3:
            raise ValueError("unobservable third write")
        if (
            not np.array_equal(t["lab"][:3], u["lab"][:3])
            or not np.array_equal(front._words(i)[:3], front._words(j)[:3])
            or not np.array_equal(h[:3], g[:3])
        ):
            changed.append([edge, sign])
        if edge not in CYCLE:
            continue
        on = CYCLE.index(edge)
        for tol in light.LEVELS:
            b = light.first(u["close"][:3], t["close"][:3], tol)
            errors = np.flatnonzero((b != predicted[edge]) & (np.arange(30) != edge))
            arms.append(
                dict(
                    source=edge,
                    sign=sign,
                    tol=tol,
                    sides=[int(b[CYCLE[(on + w) % 6]]) for w in (-1, 1)],
                    opposite=int(b[CYCLE[(on + 3) % 6]]),
                    other_errors=errors.tolist(),
                )
            )
    summaries = []
    for tol in light.LEVELS:
        a = [v for v in arms if v["tol"] == tol]
        if len(a) != 12:
            raise ValueError("incomplete")
        summaries.append(
            dict(
                tol=tol,
                early=sum(y == 1 for v in a for y in v["sides"]),
                late=sum(v["opposite"] > 2 for v in a),
                exact_three=sum(v["opposite"] == 3 for v in a),
                errors_of_348=sum(len(v["other_errors"]) for v in a),
            )
        )
    return dict(
        receipt=packet.digest(archive.paths("response")[0]),
        opening=archive.SEED,
        writes=writes,
        changed=changed,
        summary=summaries,
        arms=arms,
    )


if __name__ == "__main__":
    results = [score(archive) for archive in (original, replica)]
    (replica.HERE / "read.json").write_text(json.dumps(results, indent=2) + "\n")
    for r in results:
        print({k: v for k, v in r.items() if k != "arms"})
