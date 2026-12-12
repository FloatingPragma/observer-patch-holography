"""Independent free evolution of all strict words with the authenticated Collider chart."""

import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np

from ..pair_response import measure as native

HERE = Path(__file__).resolve().parent
N = 1024
Q = 10**12


def integer(x):
    return np.rint(x * Q).astype(np.int64).tolist()


def receiver(z):
    """The c1 inverse returns a blank or one of two distinct address words."""
    v0 = np.broadcast_to(native.J[:, 1], (len(z), 3))
    v1 = np.broadcast_to(native.J[:, 2], (len(z), 3))

    def clicks(phase):
        p = (v0 * v0 + v1 * v1) / 2 + v0 * v1 * (phase * z[:, None]).real
        np.testing.assert_allclose(p.sum(axis=1), 1, atol=1e-13, rtol=0)
        assert np.min(p) > -1e-13
        return p

    a, b, c = [clicks(t) for t in (1, 1j, -1j)]
    np.testing.assert_allclose((b + c) / 2, (v0 * v0 + v1 * v1) / 2, atol=1e-13, rtol=0)
    return np.column_stack([a[:, 0], b[:, 0], c[:, 0], b[:, 2], c[:, 2]])


def free(field, gate, pairs):
    """Evolve by elementary mode turns. Measure the calibrated real seam pulses separately."""
    words = list(product((0, 1), repeat=3))
    # Each history starts at the actual birth displacement. The free
    # rotation is iterated, with no reference to the optical calibration.
    D = gate.kicks @ np.array(words).T
    shares = field.shares(D)
    alpha = (
        shares["c"]
        / field.w[:, None]
        * (
            (field.Om - 0.5j * field.h * field.w) / np.sqrt(2 * native.KAPPA * field.Om)
        )[:, None]
    )
    theta = field.h * np.sum(shares["DG"] ** 2, axis=0) / (2 * native.KAPPA)
    rotation = (1 - field.h**2 * field.w / 2) - 1j * field.h * field.Om
    vec = alpha.copy()
    coeff = np.ones(len(words), dtype=complex)
    origin = np.exp(-1j * theta)
    # Putting the seam shift back at measurement permits direct interference.
    histories = []
    for _ in range(N + 1):
        phase = np.exp(1j * np.sum(alpha.conj() * vec, axis=0).imag)
        histories.append((coeff * phase, vec - alpha))
        coeff = coeff * origin
        vec = rotation[:, None] * vec
    arms = []
    for i, pair in enumerate(pairs):
        others = [j for j in range(3) if j != i]
        for bits in [(0, 0), (1, 0), (0, 1), (1, 1)]:
            initial = [0, 0, 0]
            for j, bit in zip(others, bits, strict=True):
                initial[j] = bit
            a = words.index(tuple(initial))
            initial[i] = 1
            b = words.index(tuple(initial))
            z = np.array(
                [gate.inner((p[a], w[:, a]), (p[b], w[:, b])) for p, w in histories]
            )
            # Norm-preserving charge sectors keep both word probabilities fixed.
            assert max(abs(abs(p[k]) - 1) for p, _ in histories for k in (a, b)) < 1e-12
            arms.append(
                dict(
                    owners=list(pair["owners"]),
                    other_words=list(bits),
                    counts=integer(receiver(z)),
                )
            )
    impulses = field.classical(gate.kicks, N + 1, watch=gate.seams)[0]
    return arms, integer(impulses)


def produce(ldc, manifest):
    f, pairs, metadata = native.preparation(ldc, manifest)
    previous = json.loads((native.HERE / "readings.json").read_bytes())
    assert json.loads(json.dumps(metadata)) == {k: previous[k] for k in metadata}
    gate = native.Instrument(f, pairs)
    bank, impulses = free(f, gate, pairs)
    return dict(
        manifest_sha256=metadata["manifest_sha256"],
        source_sha256=native.sha(native.HERE / "readings.json"),
        design_sha256=native.sha(HERE / "DESIGN.md"),
        acquisition_sha256=native.sha(HERE / "acquire.py"),
        divisions=Q,
        fields=impulses,
        column_order=["blank_0", "blank_+i", "blank_-i", "moved_+i", "moved_-i"],
        arms=bank,
    )


def verify(old, new):
    for a, b in zip(old.pop("arms"), new.pop("arms"), strict=True):
        np.testing.assert_allclose(a.pop("counts"), b.pop("counts"), rtol=0, atol=20)
        assert a == b
    np.testing.assert_allclose(old.pop("fields"), new.pop("fields"), rtol=0, atol=20)
    assert old == new


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ap = argparse.ArgumentParser()
    ap.add_argument("--ldc", type=Path, default=native.LDC)
    ap.add_argument("--manifest", type=Path, default=native.MANIFEST)
    ap.add_argument("--archive-only", action="store_true")
    ap.add_argument("--write", action="store_true")
    opts = ap.parse_args()
    observed = produce(opts.ldc.resolve(), None if opts.archive_only else opts.manifest)
    destination = HERE / "records.json"
    if opts.write:
        with destination.open("x") as out:
            out.write(json.dumps(observed, separators=(",", ":")) + "\n")
    else:
        verify(json.loads(destination.read_bytes()), observed)
    print(
        "All eight charge words, 12 release comparisons and 1,025 free appointments verified."
    )
