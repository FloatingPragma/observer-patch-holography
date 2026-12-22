"""Test charge motion and work on the very same rotated interval."""

import json
from scipy.stats import norm
import numpy as np
from . import read, current
from .. import records
from ..cycles import paths


def run():
    subset = read.HERE / "distance.json"
    scan = json.loads(subset.read_bytes())
    assert (
        scan["manifest"]
        == read.PIN
        == records.booking.digest(read.ROOT / "manifest.json")
    )
    n = sum(map(len, scan["cases"].values()))
    # Conservatively reserve eight tests on every single-pair interval, even
    # though we only read the additional motion scores on proper-turn cases.
    level = 0.01 / (8 * n)
    threshold = float(norm.isf(level / 2))
    cases = []
    for key, info, tape in records.cases(read.ROOT):
        mesh, left, right, u, v, x = paths.arrangements(info, tape["lab"])
        D = np.zeros((mesh.n, len(mesh.pair)), int)
        D[mesh.pair[:, 0], np.arange(len(mesh.pair))] = 1
        D[mesh.pair[:, 1], np.arange(len(mesh.pair))] = -1
        q0 = np.asarray(info["initial_loads"]) - 1
        q = q0 + np.cumsum((x - u) @ D.T, axis=0)
        for r in scan["cases"][key]:
            if "turn" not in r["classes"]:
                continue
            i, j = r["i"], r["j"]
            for t, k in ((i, "u"), (j, "v")):
                assert [q[t - 1].argmin(), q[t - 1].argmax()] == r[k]
            assert np.all((abs(q[i - 1 : j])).sum(axis=1) == 2)
            count, cuts, events = current.trace(
                r, q[i - 1 : j], mesh, tuple(a[i:j] for a in (left, right, u, v, x))
            )
            geo = current.embed(info, r, count, cuts, events)
            held = (tape["lo"][i : j + 1] + tape["hi"][i : j + 1]) / 2
            raw = current.statistics(D, q0, q[i - 1 : j], held)
            summary = current.summarize([raw])
            scores = {k: summary[k]["z"] if summary[k] else None for k in current.TESTS}
            low = {k: x["value"] - threshold * x["se"] for k, x in r["score"].items()}
            resolved = bool(
                min(low.values()) > 0
                and all(z is not None and z > threshold for z in scores.values())
                and summary["two_sided"] >= level
            )
            cases.append(
                dict(
                    key=key,
                    i=i,
                    j=j,
                    lower=low,
                    z=scores,
                    tail=summary["two_sided"],
                    peak=max(geo[k]["peak"] for k in current.SIGNS),
                    clear=resolved,
                )
            )
    return dict(
        input=records.booking.digest(subset),
        slots=n * 8,
        level=level,
        threshold=threshold,
        cases=cases,
    )


if __name__ == "__main__":
    data = run()
    (read.HERE / "overlap.json").write_text(
        json.dumps(data, indent=1, allow_nan=False) + "\n"
    )
    print(data["threshold"], [r for r in data["cases"] if min(r["lower"].values()) > 0])
