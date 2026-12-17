"""Recover one repeat from a single receiver's signed calibration counts.

No contact order, return time, exit reading or other receiver enters recover.
The inverse is certified against the quarter grid of four v4 layers. The
doubled real Gram test uses Python integers throughout the elimination.
"""

import json
from math import exp, sqrt

import numpy as np

from .flight import spectrum
from .registration import HERE, digest

FILE = HERE / "signed_pilots.json"
NAMES = "ABCDEFG"
LIMIT = 32
EPS = 0.001


def read():
    tape = json.loads(FILE.read_bytes())
    reg = json.loads((HERE / "meeting_source.json").read_bytes())
    assert tape["registration_sha256"] == digest(HERE / "meeting_source.json")
    assert all(tape[k] == reg[k] for k in ("release", "run", "seed", "manifest_sha256"))
    assert [tape["sites"][n] for n in NAMES] == reg["fork"]
    assert tape["writes_per_repeat"] == 4 and tape["receiver_order"] == NAMES
    assert tape["attempts"] == 2**26 and tape["port"] == 0
    return tape


def contrasts(counts, attempts):
    """One yes frequency per signed input. P[0,1] is imaginary at port 0."""
    p = spectrum()[0, 0, 1]
    assert abs(p.real) < 1e-14 and p.imag > 0
    assert abs(4 * p.imag**2 - (5 + sqrt(5)) / 10) < 1e-14
    a, b, c, d = np.moveaxis(np.asarray(counts, dtype=float) / attempts, -1, 0)
    return ((a - c) - 1j * (b - d)) / (2 * p)


def worst(z):
    return float(max(abs(z.real).max(), abs(z.imag).max()))


def rows(u, i, count=LIMIT + 1):
    out = [np.eye(len(u), dtype=complex)[i]]
    for _ in range(count - 1):
        out.append(out[-1] @ u)
    return np.array(out)


def as_real(a):
    return np.block([[a.real, -a.imag], [a.imag, a.real]])


def positive_pivots(a):
    """Fraction-free Sylvester test, with no row permutations."""
    a = a.copy()
    previous = 1
    for k in range(len(a)):
        pivot = a[k, k]
        if pivot <= 0:
            return False
        b = a[k + 1 :, k + 1 :] * pivot - a[k + 1 :, k, None] * a[k, None, k + 1 :]
        assert not (b % previous).any()
        a[k + 1 :, k + 1 :] = b // previous
        previous = pivot
    return True


def separated(u, i):
    # Certify sigma_min(O) > 2/5 where O uses times 0 to 31. Scale
    # every squared norm by 25*16^31. Each row pair is real and imaginary.
    n = len(u)
    step = as_real(u * 4).astype(np.int64).astype(object)
    r = np.eye(2 * n, dtype=np.int64).astype(object)[[i, i + n]]
    gram = np.zeros((2 * n, 2 * n), dtype=object)
    for _ in range(LIMIT):
        gram = 16 * gram + r.T @ r
        r = r @ step
    return positive_pivots(
        25 * gram - 4 * 16 ** (LIMIT - 1) * np.eye(2 * n, dtype=int).astype(object)
    )


def recover(observed, i):
    """A single observer sees calibration launches from each named source."""
    n = len(NAMES)
    if observed.shape != (LIMIT + 1, n):
        raise ValueError("Expected each launch and 33 local stops")
    guess = np.linalg.lstsq(observed[:-1], observed[1:], rcond=None)[0]
    local = np.round(guess * 4) / 4
    if not np.array_equal(local.conj().T @ local, np.eye(n)):
        raise ValueError("No unitary certificate")
    root = np.round(observed[0, i])
    # In a basis with unknown quarter turns, the preserved uniform
    # preparation gives one unit eigenvector. Fix its phase by the home test.
    v = np.linalg.svd(np.eye(n) - local)[2][-1].conj()
    if abs(v[i]) < 1e-6:
        raise ValueError("Missing local phase")
    g = root * np.round((v / v[i]).conj())
    if not np.all(abs(g) == 1):
        raise ValueError("No consistent quarter turns")
    u = g[:, None] * local * g.conj()
    if not np.array_equal(u.sum(axis=1), np.ones(n)):
        raise ValueError("No stationary reference")
    trace = rows(u, i)
    error = worst(trace * g - observed)
    if error > EPS - 1e-10 or not separated(local, i):
        raise ValueError("Unresolved repeat")
    # Any alternative has the same phase at the home reading and
    # 4 eps sqrt(2*32*7) < .4 * .25, forcing equality on the lattice.
    assert 4 * EPS * sqrt(2 * LIMIT * n) < 0.4 / 4
    return (
        u,
        g,
        {
            "peak_component_error": error,
            "least_singular_value": float(
                np.linalg.svd(trace[:-1], compute_uv=False)[-1]
            ),
            "lower_bound_verified": True,
        },
    )


def integrated(u):
    """Solve the steady response to all balanced sources in units of 1/98.

    The denominator is a certificate for these seven measurements.
    Check both inverse identities and both zero sums with small integers.
    """
    n = len(u)
    z = np.round(98 * np.linalg.inv(np.eye(n) - u + 1 / n) - 98 / n)
    step = 4 * (np.eye(n) - u)
    assert np.array_equal(step, np.round(step)) and abs(step).max() <= 8
    assert abs(z).max() < 1000 and n == 7
    for axis in [0, 1]:
        assert not z.sum(axis=axis).any()
    for product in (step @ z, z @ step):
        assert np.array_equal(product, 56 * (7 * np.eye(n) - 1))
    return z


def sampling(tape):
    """Two independent yes frequencies per component and a total-risk bound."""
    n = tape["attempts"]
    # Allow decimal rounding of input probabilities and detector coefficients.
    count = sum(np.size(tape[k]) // 2 for k in ("calibration", "exit_yes", "queries"))
    prob = 2 * count * exp(-n * 0.7236 * (EPS - 1e-11) ** 2)
    pure = 2 * np.size(tape["presence"]) * exp(-2 * n * (0.0006 - 1e-11) ** 2)
    return {
        "components": count,
        "component_allowance": EPS,
        "presence_allowance": 0.0006,
        "total_risk": prob + pure,
    }


def run():
    tape = read()
    data = contrasts(tape["calibration"], tape["attempts"])
    trials = [recover(data[:, i], i) for i in range(len(NAMES))]
    u, g, _ = trials[0]
    assert all(np.array_equal(a, u) and np.array_equal(b, g) for a, b, _ in trials)
    return {
        "manifest_sha256": tape["manifest_sha256"],
        "pilots_sha256": digest(FILE),
        "sampling": sampling(tape),
        "site_order": NAMES,
        "receive": {k: r[-1] for k, r in zip(NAMES, trials, strict=True)},
        "inferred_quarter_turns": [(1, 1j, -1, -1j).index(x) for x in g],
        "real_times_four": (4 * u.real).astype(int).tolist(),
        "imaginary_times_four": (4 * u.imag).astype(int).tolist(),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
