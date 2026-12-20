"""Conditional on earlier signs and the matched input stream at other detectors."""

import json
import numpy as np

from ...unison_reply import packet, front
from ...unison_knot import predict
from ...unison_loom import reader as field
from ...chime import ports
from . import acquire as A, memory


def from_opening(info, t):
    """Reconstruct only the 6→16 path. Withhold all hand signs and closes."""
    mesh = field.layout(info)
    w = front._words(info)[:3]
    np.testing.assert_array_equal(w[:, 6], [[12, 40, 50], [40, 40, 40], [28, 10, 10]])
    np.testing.assert_array_equal(w[2, 16], [28, 12, 40])
    np.testing.assert_array_equal(t["lab"][1:3, 6], [[16, 15, 0]] * 2)
    np.testing.assert_array_equal(t["lab"][2, 16], [11, 6, 7])
    E = np.zeros((30, 5, 5), complex)
    gains = front._gains(mesh, w, t["lab"][:3])
    for j, f in enumerate(gains):
        m = E[:, :3, :3].trace(axis1=1, axis2=2).imag
        x = (t["lo"][j] + t["hi"][j]) / 2 - m
        d = (t["lo"][j] - t["hi"][j]) / 2

        def turn(price):
            angle = d * np.sqrt((1 + (1 + 2 * abs(m) - price) / (x * x + d * d)) / 3)
            return field.pulses(ports.H[mesh.port], angle)

        if j == 0:
            link = turn(0)
        else:
            turns = turn(f * f + 2 * m * f)

            def pulse(a, b):
                (e,) = np.flatnonzero((mesh.pair == sorted([a, b])).all(axis=1))
                return turns[e] if a < b else turns[e].conj().T

            if j == 1:
                keep = pulse(6, 0) @ pulse(6, 15) @ pulse(6, 16)
            else:
                np.testing.assert_array_equal(mesh.pair[20], [6, 16])
                end = pulse(16, 7) @ link[20] @ pulse(6, 16)
                step = predict._tick()
                ready = step @ field.RESET

                def p(v):
                    return float(abs(np.vdot(predict.native(16), end @ step @ v)) ** 2)

                return dict(
                    carry=p(keep @ ready),
                    reset=p(field.RESET),
                    skip_idle_pulses=p(ready),
                )
        _, force = field.loops_and_gradient(mesh, link)
        E = E + f[:, None, None] * field.Y - force / 3
        link = link @ field.drift(E)


def report():
    ref = {arm[-1]: r for arm, _, r in A.load() if arm[:2] == (1, 1)}
    if ref[0][0] != ref[1][0]:
        raise ValueError("different load words")
    np.testing.assert_array_equal(ref[0][2][:2], ref[1][2][:2])
    intervals = {s: [[0.0, 1.0], [0.0, 1.0]] for s in (5, 16)}
    n = writes = 0
    for (flip, site, k), probe, (i, t, h) in memory.load():
        n += 1
        writes += len(h)
        base, u, g = ref[flip]
        np.testing.assert_array_equal(front._words(i)[:3], front._words(base)[:3])
        for name in t:
            np.testing.assert_array_equal(t[name][:3], u[name][:3])
        np.testing.assert_array_equal(h[:2], g[:2])
        np.testing.assert_array_equal(h[2, :site], g[2, :site])
        np.testing.assert_array_equal(np.flatnonzero(h[2]), [5, 11, 16])
        b = intervals[site][flip]
        if probe != sum(b) / 2:
            raise ValueError("wrong midpoint")
        b[int(h[2, site] < 0)] = probe
    a, b = intervals[16]
    return dict(
        receipt=packet.digest(memory.paths("memory")[0]),
        settlements=n,
        writes=writes,
        intervals={str(k): v for k, v in intervals.items()},
        paths=[from_opening(*ref[flip][:2]) for flip in (0, 1)],
        difference16=[a[0] - b[1], a[1] - b[0]],
    )


if __name__ == "__main__":
    data = report()
    (A.HERE / "thresholds.json").write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n"
    )
    print(data)
