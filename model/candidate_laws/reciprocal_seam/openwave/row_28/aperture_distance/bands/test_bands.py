"""Check a third packet independently, with integer drives in the field recurrence."""

from fractions import Fraction as F
import json
from pathlib import Path

from . import read

f = read.f
RECEIPT = json.loads(Path(__file__).with_name("record.json").read_bytes())


def test_replay():
    assert read.record() == RECEIPT


def test_chirped():
    # From rest. A packet advances by atan(3/4) then atan(4/3).
    cmd = [[5, 5, 0], [5, 4, 3], [5, 0, 5]]
    _, cols, n, _, *_ = f.pilot.geometry()
    sides = f.pilot.signs(cols)
    step_weights = {i: F(2, 3 * count) for i, count in enumerate(n)}
    for j, a in enumerate(f.SEND):
        for channel in range(3):
            previous = current = {}
            last = 0
            history = []
            for t in range(7):
                # E_t = (2-M)E_{t-1} - E_{t-2} + drive_t - drive_{t-1}.
                assert all(len(sides[e]) == 2 for e in current)
                values = f.pilot.predict(cols, step_weights, current)
                amplitude = cmd[t][channel] if t < 3 else 0
                step = {
                    k: current.get(k, 0)
                    - previous.get(k, 0)
                    + values.get(k, 0)
                    + cols[a].get(k, 0) * (amplitude - last)
                    for k in set(current) | set(previous) | set(values) | set(cols[a])
                }
                previous, current = current, {k: v for k, v in step.items() if v}
                last = amplitude
                history.append(current)
                if t < 4:
                    continue
                for b in f.LISTEN:
                    result = RECEIPT["receivers"][str(b)]
                    rim = f.sky.rim(cols[b], n[b])
                    sample = [
                        -cols[b][e] * x.get(e, 0)
                        for x in history[-1 - result["memory"] :][::-1]
                        for e in rim
                    ]
                    response = sum(
                        F(w) * v
                        for w, v in zip(result["coefficients"], sample, strict=True)
                    )
                    assert response == F(result["gains"][j]) * cmd[t - 4][channel]
