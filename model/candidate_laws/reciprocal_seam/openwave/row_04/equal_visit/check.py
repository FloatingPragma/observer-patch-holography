"""Independent number series and retimed sorter from a face spectral measure."""

from math import factorial
from .acquire import HERE, UNIT, WAITS, chart, digest
import json
import numpy as np
from scipy.linalg import eigh
import argparse


def scalar(x):
    return round(float(x), 11)


def number_counts(s, t, z):
    # L = s - t + i z. Common Poisson prefactor cancels between numerator
    # and normalization. Complex powers enter only through their real parts.
    c = s - t + 1j * z
    w = t.copy()
    norm = w.copy()
    lost = w * 0.5
    for n in range(2, 13):
        f = float(factorial(n))
        w = (s**n - (c**n).real) / f
        norm += w
        lost += w / 2**n
    return np.exp(-s) * norm / 4, t / norm, lost / norm, norm


def sort(s, t, z, norm):
    A = (t + 1j * z) / np.sqrt(2 * t)
    B = (-t + 1j * z) / np.sqrt(2 * t)
    stay = sum(
        (
            abs(a - b) ** 2 / (2 * float(factorial(n)))
            for n, (a, b) in enumerate(((A**j, B**j) for j in range(1, 13)), 1)
        )
    )
    return 1 - stay / norm


def bank(data):
    t, c, A, D, strict, sha = chart(data["level"])
    assert data["archive_sha256"] == sha and data["outside"] == []
    raw = np.asarray(data["rows"])
    assert np.array_equal(raw[:, :2], t.seams)
    assert np.array_equal(raw[:, 2], [strict.get(e, 0) for e in t.seams])
    live = np.flatnonzero(c.getnnz(axis=1))
    assert np.array_equal(live, np.flatnonzero(raw[:, 3]))
    # Generalized eigenproblem in the unscaled face basis.
    k, V = eigh((c.T @ c).toarray(), np.diag(A), driver="gvd")
    k, V = k[1:], V[:, 1:]
    rotations = np.exp(1j * np.outer(2 * np.arcsin(np.sqrt(k) / 6), WAITS))
    levels = []
    for start in range(0, len(live), 128):
        ids = live[start : start + 128]
        r = raw[ids, 3:] / UNIT
        weights = (c[ids] @ V) ** 2
        # One-step impulse from the measured flux, including symmetric momentum.
        s_i = weights / (36 * np.sqrt(k * (1 - k / 36)))
        s = np.sum(s_i, axis=1)
        pieces = s_i * k / 18
        t0 = pieces.sum(axis=1)
        z = np.sum(weights, axis=1) / 108
        flag, one, left, norm = number_counts(s, t0, z)
        out = sort(s, t0, z, norm)
        both = 1 - 2 * left
        predicted = np.column_stack((flag, left, both, out, 1 - 2 * both - out, one))
        np.testing.assert_allclose(predicted, r[:, :6], atol=6e-12, rtol=0)
        lag = one[:, None] * abs((pieces @ rotations) / t0[:, None]) ** 2
        np.testing.assert_allclose(lag[:, 1], r[:, 6], atol=6e-12, rtol=0)
        levels.append(lag)
    return np.vstack(levels)


def describe(raw, lag):
    v = raw[raw[:, 3] > 0]
    r = v[:, 3:] / UNIT
    assert len(r) == len(lag)
    return dict(
        contacts=len(raw),
        launching=len(r),
        mean_success=scalar(np.mean(raw[:, 3] / UNIT)),
        min_success=scalar(min(r[:, 0])),
        max_success=scalar(max(r[:, 0])),
        detector_lower=scalar(min(r[:, 4])),
        one_min=scalar(min(r[:, 5])),
        one_max=scalar(max(r[:, 5])),
        witness=v[np.argmin(r[:, 4]), :2].tolist(),
        marked_max=scalar(max(r[:, 7])),
        no_swap_min=scalar(np.min(r[:, 10:])),
        no_swap_max=scalar(np.max(r[:, 10:])),
        frozen=[
            dict(
                wait=n,
                minimum=scalar(min(x)),
                maximum=scalar(max(x)),
                over_94=int(sum(x > 0.94)),
            )
            for n, x in zip(WAITS, lag.T)
        ],
    )


def result():
    path = HERE / "trials.json"
    data = json.loads(path.read_bytes())
    assert data["design_sha256"] == digest(HERE / "DESIGN.md")
    stop = [bank(d) for d in data["charts"]]
    records = [np.array(d["rows"]) for d in data["charts"]]
    raw = np.vstack(records)
    lag = np.vstack(stop)
    actual = raw[raw[:, 2] != 0]
    return dict(
        release=data["release"],
        manifests=[d["manifest_sha256"] for d in data["charts"]],
        control_sha256=digest(HERE / "CONTROL.md"),
        source_sha256=digest(path),
        levels=[describe(r, s) for r, s in zip(records, stop)],
        native=describe(actual, lag[raw[raw[:, 3] > 0, 2] != 0]),
        all=describe(raw, lag),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--write", action="store_true")
    answer = result()
    dest = HERE / "result.json"
    if p.parse_args().write:
        dest.write_text(json.dumps(answer, indent=2) + "\n")
    assert answer == json.loads(dest.read_bytes())
    print(answer["all"])
