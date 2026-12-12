"""Independent unit profiles versus two return quadratures, keeping absolute gain."""

import cmath
import json
import numpy as np

from spatial import HERE, profiles, read


def powers(hits, work, geometry, phase=0.0):
    total = work.sum(axis=1)
    assert max(abs(total[0] - total[1])) < 5e-12
    d = 2 * work[:, 0] - total
    turn = cmath.exp(1j * phase)
    z = turn * complex(*(2 * hits[:, 0] - 1))
    if abs(z) < 1e-8:
        return None
    cross = turn * (d[0] + 1j * d[1]) / z
    return (total[0] + cross) / (2 * geometry)


def check(data, receipt):
    _, modes, _, groups = profiles(data["seams"])
    worst = [0.0, 0.0, 0.0]
    trials = receipt["trials"]
    div = receipt["divisions"]
    for k in range(len(data["banks"])):
        pooled = []
        reference = []
        for i, source in enumerate(data["targets"]):
            a, b = source["owners"]
            left, right = modes[a], modes[b]
            geometric = np.array(
                [sum((left[g] ** 2 + right[g] ** 2) / 2) for g in groups]
            )
            coherent = np.array([sum(((left[g] + right[g]) / 2) ** 2) for g in groups])
            prediction = coherent / geometric
            index = [row for row in trials if row["bank"] == k and row["receiver"] == i]
            assert len(index) == 4
            for name in ["marked", "coherent"]:
                p = np.array([t[name]["probabilities"] for t in index]) / div
                w = np.array([t[name]["work_by_band"] for t in index]) / div
                for ph, work in list(zip(p, w, strict=True)) + [
                    (p.mean(axis=0), w.mean(axis=0))
                ]:
                    value = powers(ph, work, geometric)
                    if name == "marked":
                        assert value is None
                        continue
                    assert value is not None
                    rotated = powers(ph, work, geometric, np.pi / 2)
                    worst = np.maximum(
                        worst,
                        [
                            max(abs(value.real - prediction)),
                            max(abs(value.imag * (2 * geometric))),
                            max(abs(rotated - value)),
                        ],
                    )
                    assert max(abs(worst)) < 1e-10
                if name == "coherent":
                    pooled.append(value.real * geometric)
                    reference.append(geometric)
                    # Multiplying all three outcome intensities leaves the
                    # returned fraction unchanged but must alter absolute power.
                    offset = w.mean(axis=0).copy()
                    offset[:, :, 3] *= 0.8
                    changed = powers(p.mean(axis=0), offset, geometric)
                    assert abs(changed[3] - 0.8 * value[3]) < 1e-12
                    assert abs(changed[3] - prediction[3]) > 0.008
        print("bank", k, "absolute", np.sum(pooled, axis=0) / np.sum(reference, axis=0))
    print("max absolute, imaginary, quarter-turn errors", worst)
    return worst


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    data, _ = read()
    check(data, json.loads((HERE / "elastic.json").read_text()))
