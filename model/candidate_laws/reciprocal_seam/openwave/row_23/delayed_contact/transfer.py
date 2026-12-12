"""Sharp A, coherent M, remote signed or charged B. Sum the complete pulse histories."""

import argparse
import json
from pathlib import Path
import numpy as np

from acquire import (
    HERE,
    PAIR,
    COUNT,
    PHASES,
    BITS,
    J,
    CHARGE,
    DIV,
    gram,
    counts,
    measure,
)


def interval(inst, phase, waves, words, ticks):
    """Simultaneous kicks on all three pairs, then remove their dressing."""
    f = inst.f
    alpha = words @ inst.alpha.T
    longitudinal = words @ inst.coulomb.T
    energy = (longitudinal**2).sum(axis=-1)
    omega = np.exp(-1j * np.asarray(ticks)[..., None] * f.phi)
    initial = waves + alpha
    out = initial * omega
    angle = ((waves - out).conj() * alpha).sum(axis=-1).imag - ticks * f.h * energy / (
        2 * measure.KAPPA
    )
    return phase * np.exp(1j * angle), out - alpha


def compare(inst, M, B, a, first, width, delay, center, duration):
    # Coalesce only histories having identical charges in each interval.
    states = np.zeros((4, 3), dtype=int)
    states[:, 0] = a
    c, v = interval(inst, 1, 0, states, first)
    states[:, M] = np.array([0, 0, 1, 1])
    c, v = interval(inst, c, v, states, width)
    coeff = np.zeros((3, 4), complex)
    for u in range(3):
        for w in range(3):
            coeff[w, 2 * BITS[u] + BITS[w]] += J[w, u] * J[u, 1] * center ** BITS[u]
    states[:, M] = CHARGE
    c, v = interval(inst, c, v, states, np.arange(delay)[:, None])
    # Precompute B's two complete output sectors and the separate seam
    # quadrature before combining final M histories.
    f = inst.f
    lift = (f.C @ (f.U / f.sA[:, None])) * np.sqrt(measure.KAPPA / (2 * f.Om))
    detector = inst.seams[B]
    signal = []
    for m in (0, 1):
        states[:, M] = m
        last = []
        for b in (0, 1):
            states[:, B] = b
            last.append(interval(inst, c, v, states, duration))
        h, amp = last[0]
        projection = amp @ lift[detector]
        meter = gram(h, amp) * (
            projection.conj()[..., :, None] + projection[..., None, :]
        )
        bank = gram(
            *(np.concatenate(terms, axis=1) for terms in zip(*last, strict=True))
        )
        signal.append((meter, bank))
    result = []
    for key in (None, *PHASES):
        output = coeff if key is None else J @ np.diag([1, 1, key]) @ coeff
        e = np.zeros(delay, complex)
        p = np.zeros((2, 3, delay), complex)
        for y in range(3):
            u = output[y]
            meter, bank = signal[BITS[y]]
            e += np.einsum("j,tjk,k->t", u.conj(), meter, u)
            for q, phase in enumerate([1, -1j]):
                for j in range(3):
                    branches = np.concatenate(
                        [
                            sum(J[j, k] * J[k, 1] for k in range(3) if BITS[k] == b)
                            * phase**b
                            * u
                            for b in (0, 1)
                        ]
                    )
                    p[q, j] += np.einsum("j,tjk,k->t", branches.conj(), bank, branches)
        assert np.max(abs(p.sum(axis=1) - 1)) < 1e-11
        assert np.max(abs(p.imag)) < 1e-11 and np.min(p.real) > -1e-11
        assert np.max(abs(e.imag)) < 1e-11
        result.append(np.column_stack([e.real, p[0, 2].real, p[1, 2].real]))
    return np.array(result)


def collect(ldc, manifest):
    f, pairs, source = measure.preparation(ldc, manifest)
    old = json.loads((PAIR / "readings.json").read_text())
    assert all(old[k] == x for k, x in json.loads(json.dumps(source)).items())
    inst = measure.Instrument(f, pairs)
    d = old["divisions"]
    trials = []
    for M, B in [(1, 2), (2, 1)]:
        firstphase = complex(*(2 * n / d - 1 for n in old["first_tick_isolated"][M]))
        gain = 2 * np.angle(firstphase) / pairs[M]["displacement"]
        track = [
            row[M][0] / d for row in old["one_source_field_by_tick_receiver_source"]
        ]
        first = next(k for k, r in enumerate(track) if abs(r) > 1e-8)
        for width in (1, 2):
            x = gain * sum(track[first : first + width])
            center = np.exp(0.5j * x)
            bank = [
                compare(inst, M, B, a, first, width, COUNT, center, 11) for a in (0, 1)
            ]
            trials.append(
                dict(
                    AMB=[0, M, B],
                    first=first,
                    width=width,
                    center=counts(-x / 2),
                    banks=counts(np.array(bank)),
                )
            )
    return dict(
        design_sha256=measure.sha(HERE / "TRANSFER_DESIGN.md"),
        reference_sha256=measure.sha(HERE / "records.json"),
        divisions=DIV,
        ages=list(range(COUNT)),
        B_records=11,
        A_words=[0, 1],
        M_settings=["omit", "0", "pi", "pi/2", "-pi/2"],
        readings=["B_seam", "B_moved", "B_moved_quarter"],
        trials=trials,
    )


if __name__ == "__main__":
    opt = argparse.ArgumentParser(description=__doc__)
    opt.add_argument("--ldc", type=Path, default=measure.LDC)
    opt.add_argument("--manifest", type=Path, default=measure.MANIFEST)
    opt.add_argument("--archive-only", action="store_true")
    opt.add_argument("--write", action="store_true")
    args = opt.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions")
    book = collect(args.ldc.resolve(), None if args.archive_only else args.manifest)
    dest = HERE / "transfers.json"
    if args.write:
        with dest.open("x") as target:
            json.dump(book, target, separators=(",", ":"))
            target.write("\n")
    elif book != json.loads(dest.read_text()):
        raise SystemExit("Three-source records differ")
    print(
        "Replayed four assignments and pulse widths, both A words, five M settings and three B readings."
    )
