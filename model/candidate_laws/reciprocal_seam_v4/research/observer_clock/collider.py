"""Check the reconstructed action on the sibling Collider's independent field reader."""

from fractions import Fraction
import json
from pathlib import Path
import subprocess
import sys

import numpy as np


def main():
    path = Path(__file__).with_name("action.json")
    record = json.loads(path.read_text())
    ldc = (
        path.resolve().parents[6] / "large-defect-collider" / "science" / "sphere_light"
    )
    sys.path.insert(0, str(ldc))
    import chart
    import light

    data = chart.load_wiring(
        subprocess.check_output(["node", str(ldc / "export_wiring.mjs"), "1"])
    )
    c = chart.build(data)
    assert int(c.seed) == record["level1"]["seed"] and c.S == 105
    raw = [(int(a), int(b)) for a, b in zip(c.seam_a, c.seam_b, strict=True)]
    orient = [tuple(sorted(t)) for t in raw]
    cols = [orient.index(tuple(e)) for e in record["oriented_seams"]]
    signs = np.array([1 if raw[i] == orient[i] else -1 for i in cols])
    y = np.zeros((c.S, len(record["train"])))
    for j, entries in enumerate(record["response_columns"]):
        for i, v in entries:
            y[i, j] = float(Fraction(v))
    k = y @ np.linalg.solve(y[record["train"]], y.T)
    e = np.eye(c.S)
    b = np.zeros((c.F, c.S))
    stepper = light.Stepper(c)
    stepper.step(e, b)
    observed = (np.eye(c.S) - e[np.ix_(cols, cols)]) * np.outer(signs, signs)
    np.testing.assert_allclose(k, observed, atol=1e-13, rtol=0)
    # New trial. Give the detector just the two terminal electric changes.
    remote = json.loads(path.with_name("receiver.json").read_text())
    sensor = record["oriented_seams"].index(remote["receiver"])
    for pair, expected in zip(
        ((3, 0), (0, 0), (0, 3)), remote["home_report"], strict=True
    ):
        e = np.zeros(c.S)
        for link, value in zip(([10, 11], [10, 13]), pair, strict=True):
            j = record["oriented_seams"].index(link)
            e[cols[j]] = signs[j] * value
        assert e[cols[sensor]] == 0
        stepper.step(e, np.zeros(c.F))
        assert abs(signs[sensor] * e[cols[sensor]] - float(Fraction(expected))) < 1e-13
    # A face pulse never used in the impulse bank. Match just its first two seam reports.
    b = np.zeros(c.F)
    b[c.plus[cols[record["oriented_seams"].index(record["home_seam"])]]] = 1
    e = np.zeros(c.S)
    previous = np.zeros(c.S)
    stepper.step(e, b)
    current = signs * e[cols]
    errors = []
    for _ in range(15):
        previous, current = current, 2 * current - previous - k @ current
        stepper.step(e, b)
        errors.append(float(max(abs(current - signs * e[cols]))))
    assert max(errors) < 1e-12
    print(c.S, "seams, all impulse columns checked. Largest pulse error", max(errors))


if __name__ == "__main__":
    main()
