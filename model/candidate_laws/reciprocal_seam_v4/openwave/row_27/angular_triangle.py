"""Single and two-mirror returns on the H8, V3, P8 triangle."""

from itertools import product
import json
from pathlib import Path

import sympy as sp

from . import aperture_delay as d

OUT = Path(__file__).with_suffix(".json")
H, V, P = d.H, d.V, d.f.P


def chart():
    (bank, weight, lap), read = d.field()
    x, live = read(V)[3]
    assert live and read(x)[0] == (V, True)
    assert read(V)[10] == (H, True) and read(V)[1] == (P, True)
    assert read(P)[2] == (V, True)
    # First four faces of aperture_clock.chart are U,C,F,X.
    eye = sp.eye(lap.rows)
    assert (V, 3) in d.f.cells(read, (H, 8))
    assert (x, 0) in d.f.cells(read, (P, 8))
    assert (P, 2) in d.f.cells(read, (V, 10))
    v = eye[:, 0] - eye[:, 3]
    assert bank[:, 0] == eye[:, 0] - eye[:, 1]
    ports = sp.Matrix.hstack(bank[:, 0], v, bank[:, 2])
    source = bank[:, 0] + bank[:, 1]
    q = weight * (3 * bank[:, 0] - 9 * v)
    assert all(z.is_integer for z in q)
    assert (source.dot(q), bank[:, 0].dot(q)) == (1, 0)
    return ports, weight, lap, read


def measure(ports, weight, lap, wait=False):
    """Propagate launch half-differences, hence zero initial background."""

    def sender(i):
        j, k = (m for m in range(3) if m != i)

        def run(a, b):
            p = ports[:, i]
            q = p * 0
            result = sp.zeros(5, 1)
            prev = sp.zeros(3, 1)
            for n in range(5):
                p = p - lap * q / 3
                q = q + weight * p
                electric = ports.T * q
                result[n] = electric[i]
                for station, gain in ((j, a), (k, b)):
                    drive = prev if wait and station == 1 else electric
                    p += gain * drive[station] * ports[:, station]
                prev = electric
            return result

        def first(signal):
            return next([n, str(z)] for n, z in enumerate(signal, 1) if z)

        blank = run(0, 0)
        both = (
            sum((a * b * run(a, b) for a, b in product((-1, 1), repeat=2)), blank * 0)
            / 4
        )
        return {
            "HVP"[j]: first(run(1, 0) - blank),
            "HVP"[k]: first(run(0, 1) - blank),
            "both": first(both),
        }

    return {name: sender(i) for i, name in enumerate("HVP")}


def report():
    ports, weight, lap, read = chart()
    short = ports.copy()
    short[:, 2] = ports[:, 1] - ports[:, 0]  # P2 = C-X
    slots = [(H, 8), (V, 3), (P, 8), (P, 2), (P, 0)]
    return {
        "manifest_sha256": d.f.MANIFEST,
        "holder_port_peer": [[a, s, read(a)[s][0]] for a, s in slots],
        "H8_V3_P8": measure(ports, weight, lap),
        "extra_V_wait": measure(ports, weight, lap, True),
        "H8_V3_P2": measure(short, weight, lap),
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
