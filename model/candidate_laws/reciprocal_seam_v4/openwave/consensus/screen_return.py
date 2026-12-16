"""Local presence readings recover the ordered guide current from sharp starts."""

from pathlib import Path
import json
import numpy as np

from ..row_28 import guide_current as field

OUT = Path(__file__).with_suffix(".json")
A = (1 - 1j) / 2
B = (1 + 1j) / 2
SAMPLES = (0, 1, 2, 3, 8, 64, 769, 770)


def ports(reference, signal):
    """Terminal probabilities on separate copies. Keep the unobserved sites."""
    arrays = np.broadcast_arrays(
        reference, signal, A * reference + B * signal, A * A * reference + B * signal
    )
    v = np.stack(arrays, axis=-1)
    return v.real**2 + v.imag**2


def read(p):
    z, w, y, m = np.moveaxis(np.asarray(p), -1, 0)
    return (2 * y - w - z) + 1j * (w + 2 * y - 4 * m)


def apparatus(maximum=field.HORIZON):
    """Four separate one-site starts. Axes are lag, output, input, setting."""
    size, i = field.geometry(maximum)
    guide = np.zeros((size, 4), complex)
    guide[i : i + 4] = A * np.eye(4)
    data = np.empty((maximum + 1, 4, 4, 4))
    for n in range(maximum + 1):
        # The reference stays on the side. Two turns per hop move any queried
        # site back without phase. Each route and question is a fresh release.
        data[n] = ports(B, guide[i : i + 4])
        if n == maximum:
            break
        for shift in (0, 1):
            u = guide[shift : size - shift].reshape(-1, 2, 4)
            u[:] = A * u + B * u[:, ::-1]
    assert np.max(np.abs(guide[:2])) == np.max(np.abs(guide[-2:])) == 0
    assert np.max(abs(np.sum(abs(guide) ** 2, axis=0) - 0.5)) < 1e-11
    return data


def ordered(records):
    # All weights enter after the binary readings, never in the launch.
    g = read(records)
    return np.prod(np.einsum("ti,ntr,ri->ni", field.PILOTS, g, field.PILOTS), axis=-1)


def forget(records):
    z, w = records[..., 0], records[..., 1]
    return np.stack([z, w, (z + w) / 2, z / 4 + w / 2], axis=-1)


def result():
    data = apparatus()
    out = ordered(data)
    ctrl = ordered(forget(data))
    target = field.theory(field.HORIZON)
    direct = field.ordered(field.tapes(field.HORIZON))
    return dict(
        size=field.geometry(field.HORIZON),
        stops=len(out),
        samples=[
            dict(
                n=n,
                raw=data[n].round(15).tolist(),
                ordered=[float(out[n].real), float(out[n].imag)],
            )
            for n in SAMPLES
        ],
        comparisons=int(data.size),
        erased_peak=float(max(abs(ctrl))),
        error_vs_formula=float(max(abs(out - target))),
        error_vs_signs=float(max(abs(out - direct))),
        contact=float((out[1] - out[1].conjugate()).imag),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(result(), indent=2, allow_nan=False) + "\n")
