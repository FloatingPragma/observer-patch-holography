"""A time correlation measured by two equal-charge v4 colour releases."""

import json
from pathlib import Path

import numpy as np

from ...dynamics import RATE, _layers
from ..rest_reference.eligible import require

OUT = Path(__file__).with_suffix(".json")
HORIZON = 770
E = np.array([1.0, 1.0, 0.0, 0.0]) / np.sqrt(2)
D = np.array([0.5, 0.5, -0.5, -0.5])
PILOTS = np.column_stack((E, D))


def geometry(maximum):
    """Two untouched sites at either end of the largest possible cone."""
    if not isinstance(maximum, int) or maximum < 1:
        raise ValueError("positive sweep horizon")
    pad = 2 * maximum + 2
    size = 2 * pad + 4
    edges = [(i, i + 1) for s in (0, 1) for i in range(s, size - 1, 2)]
    layers = _layers(edges)
    require(len(layers) == 2 and len(layers[0]) == size // 2, "alternation")
    return size, pad


def tapes(maximum, rate=RATE):
    """Terminal X and Y signs on fresh coherent colour pilots, all attempts."""
    size, start = geometry(maximum)
    psi = np.zeros((size, 2), complex)
    psi[start : start + 4] = PILOTS
    out = np.empty((maximum + 1, 4, 2), complex)
    phase = np.exp(-2j * rate)
    same = (1 + phase) / 2
    transfer = (1 - phase) / 2
    for n in range(maximum + 1):
        out[n] = psi[start : start + 4]
        if n == maximum:
            break
        for shift in (0, 1):
            pairs = psi[shift : size - shift].reshape(-1, 2, 2)
            # One charge sector, reference all colour 1. Even unchanged, odd at phase -i.
            pairs[:] = same * pairs + transfer * pairs[:, ::-1]
    require(abs(psi[:2]) < 1e-12, "left limit")
    require(abs(psi[-2:]) < 1e-12, "right limit")
    require(abs(np.linalg.norm(psi, axis=0) - 1) < 1e-10, "population")
    ans = (1 + np.stack([out.real, out.imag], axis=-1)) / 2
    require((ans >= -1e-13) & (ans <= 1 + 1e-13), "local sign frequencies")
    return ans


def read(data):
    x, y = np.moveaxis(2 * np.asarray(data) - 1, -1, 0)
    if x.shape[-2:] != (4, 2):
        raise ValueError("four sites and two pilots")
    return np.sum((x + 1j * y) * PILOTS, axis=-2)


def ordered(data):
    return np.prod(read(data), axis=-1)


def theory(maximum):
    n = np.arange(maximum + 1)
    k = np.arange(1, maximum // 2 + 1)
    c = np.r_[1.0, np.cumprod((2 * k - 1) / (2 * k))]
    value = -0.5 * c[n // 2] ** 2 / (n + np.where(n % 2 == 0, -1, 1)) + 0j
    value[0] = 1
    if maximum > 0:
        value[1] = -0.25 - 0.5j
    return value


def smooth(x, n):
    """Common, fixed half / quarter timing weights on fresh copies."""
    return (x[n - 1] + 2 * x[n] + x[n + 1]) / 4


def real_array(z, digits=14):
    return np.round(np.stack([z.real, z.imag], axis=-1), digits).tolist()


def report():
    maximum = HORIZON
    trials = tapes(maximum)
    observed = ordered(trials)
    forecast = theory(maximum)
    require(abs(observed - forecast) < 1e-12, "all return lags")
    frozen = ordered(tapes(5, 0))
    require(abs(frozen - 1) < 1e-12, "frozen comparison")
    ages = np.array(
        [0, 1, 2, 3, 4, 7, 8, 16, 31, 32, 63, 64, 127, 128, 255, 256, 511, 512, 769]
    )
    n = np.arange(2, maximum)
    correct = -np.pi * n**2 * smooth(observed, n).real
    control = read(trials)[:, 0] ** 2
    held = []
    for lag in [16, 32, 64, 128, 256, 512]:
        at = n >= lag
        held.append(
            dict(
                first_lag=lag,
                raw_max=round(
                    float(np.max(abs(1 + np.pi * n[at] ** 2 * observed[n[at]]))), 10
                ),
                averaged_max=round(float(np.max(abs(1 - correct[at]))), 10),
            )
        )
    return dict(
        law="reciprocal_seam_v4",
        preparation="two supplied open A then B colour paths, fixed compensating exterior",
        maximum_sweeps=maximum,
        holders_per_path=geometry(maximum)[0],
        first_tap=geometry(maximum)[1],
        writes_per_sweep=2,
        sampled_sweeps=ages.tolist(),
        sign_plus_X_Y=trials[ages].round(14).tolist(),
        current=real_array(observed[ages]),
        two_even_control=real_array(control[ages]),
        all_lag_errors_below=1e-12,
        relative_errors=held,
        contact_sum_through_769=round(float(1 + 2 * sum(observed[1:770].real)), 12),
        imaginary_first_moment=round(float(2 * positive_lag_moment(observed)), 10),
    )


def positive_lag_moment(values):
    return np.arange(len(values)) @ values.imag


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
