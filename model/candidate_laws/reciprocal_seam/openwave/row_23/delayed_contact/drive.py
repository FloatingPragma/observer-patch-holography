"""Actual charged 1-record pulses, a preparation independent split and fixed B time."""

import argparse
import json
from pathlib import Path
import numpy as np
from acquire import HERE, PAIR, measure, counts, DIV
from transfer import interval
from read import calibrate

EPS = 1e-4
AGE = 11
ARRIVAL = 2


def schedules(trace, n, gap):
    impulse = np.diff(trace[ARRIVAL - 1 : ARRIVAL + n])
    assert np.max(abs(trace[:ARRIVAL])) < 1e-12
    for multiple in (0.5, 1, 2):
        desired = EPS * np.exp(1j * multiple * gap * np.arange(n - 1, -1, -1))
        probabilities = np.zeros(n, complex)
        for k in range(n):
            probabilities[k] = (
                desired[k] - np.dot(impulse[1 : k + 1], probabilities[:k][::-1])
            ) / impulse[0]
        assert np.abs(probabilities).sum() < 1
        assert np.max(abs(np.convolve(probabilities, impulse)[:n] - desired)) < 1e-12
        yield multiple, probabilities


def reduce_history(inst, A, M, n, base, *, keep_splits=False):
    """Propagate the selected pulse and both M alternatives in calendar order."""
    T = n + ARRIVAL
    f = inst.f
    lift = (f.C @ (f.U / f.sA[:, None])) * np.sqrt(measure.KAPPA / (2 * f.Om))
    detector = inst.seams[0]
    # Include no pulse at index n. Repeating the starts in blocks bounds memory.
    launch = np.arange(n + 1)[None, :, None]
    parts = []
    for r in range(0, n, 16):
        split = np.arange(r + ARRIVAL, r + ARRIVAL + 16)[:, None, None]
        bit = np.array([0, 1])[None, None, :]

        def event(c, v, length, outbound, moved):
            words = np.zeros(
                (*np.broadcast_shapes(length.shape, outbound.shape, moved.shape), 3)
            )
            words[..., A] = outbound
            words[..., M] = moved
            return interval(inst, c, v, words, length)

        empty = np.array(0)
        c, v = event(1, 0, np.maximum(launch - split, 0), empty, bit)
        c, v = event(c, v, np.array(1), launch < n, bit * (split <= launch))
        c, v = event(c, v, np.maximum(split - launch - 1, 0), empty, empty)
        c, v = event(c, v, T - np.maximum(split, launch + 1), empty, bit)
        blocks = []
        for out in (np.array(0), np.array(1)):
            amp, fields = event(c, v, np.array(AGE), empty, out)
            on = fields @ lift[detector]
            x, y = fields[..., 0, :], fields[..., 1, :]
            overlap = (
                amp[..., 0].conj()
                * amp[..., 1]
                * np.exp(
                    -0.5 * np.sum(abs(x - y) ** 2, axis=-1)
                    + 1j * np.sum(x.conj() * y, axis=-1).imag
                )
            )
            blocks.append(
                (
                    2 * on[..., 0].real,
                    2 * on[..., 1].real,
                    2 * ((on[..., 0].conj() + on[..., 1]) * overlap).real,
                )
            )
        x, y, cross = blocks[0]
        u, v, mix = blocks[1]
        omit = (3 * x + v) / 4
        # The moved output amplitude on the two histories is (+1,-1)/4.
        # A private mark removes their off-diagonal terms.
        marked = (3 * x + y) / 4 + (u + v - x - y) / 16
        full = marked + (cross - mix) / 16
        parts.append(np.stack([full, omit, marked], axis=-1))
    bank = np.concatenate(parts, axis=0)
    assert bank.shape == (n, n + 1, 3)
    assert (
        np.max(
            abs((bank[:, :, 2] - bank[:, :, 1]) - (bank[:, -1:, 2] - bank[:, -1:, 1]))
        )
        < 1e-11
    )
    assert np.max(abs(bank[:, :, 1] - bank[:, -1:, 1] - base[None, :])) < 1e-11
    return bank if keep_splits else bank.mean(axis=0)


def collect(ldc, manifest):
    f, pairs, source = measure.preparation(ldc, manifest)
    old = json.loads((PAIR / "readings.json").read_text())
    assert all(old[k] == x for k, x in json.loads(json.dumps(source)).items())
    optics = json.loads((PAIR / "modes.json").read_text())
    inst = measure.Instrument(f, pairs)
    calibration = json.loads((HERE / "controls.json").read_text())
    pulse = np.array(calibration["single_source"]) / calibration["divisions"]
    banks = []
    for A, M in [(1, 2), (2, 1)]:
        gap = calibrate(M, old, optics)[0]
        for n in (128, 256):
            T = n + ARRIVAL
            times = T + AGE - np.arange(n)
            base = np.r_[pulse[times, 0, A] - pulse[times - 1, 0, A], 0]
            runs = list(schedules(pulse[:, M, A], n, gap))
            means = reduce_history(inst, A, M, n, base)
            shots = []
            for rate, weight in runs:
                mixtures = []
                for z in (weight.real, weight.imag):
                    for sign in (1, -1):
                        p = np.maximum(sign * z, 0)
                        law = np.r_[p, 1 - p.sum()]
                        assert min(law) >= 0
                        mixtures.append(
                            dict(
                                pulse_probability=counts(p.sum()),
                                means=counts(law @ means),
                            )
                        )
                shots.append(dict(scale=rate, mixtures=mixtures))
            banks.append(
                dict(AMB=[A, M, 0], N=n, launch_index_means=counts(means), shots=shots)
            )
    return dict(
        design_sha256=measure.sha(HERE / "DRIVE_DESIGN.md"),
        controls_sha256=measure.sha(HERE / "controls.json"),
        divisions=DIV,
        incident_amplitude=EPS,
        receiver_records=AGE,
        order=["cos+", "cos-", "sin+", "sin-"],
        settings=["unmarked", "omitted", "marked"],
        banks=banks,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc", type=Path, default=measure.LDC)
    parser.add_argument("--manifest", type=Path, default=measure.MANIFEST)
    parser.add_argument("--archive-only", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions")
    data = collect(args.ldc.resolve(), None if args.archive_only else args.manifest)
    dest = HERE / "drive.json"
    if args.write:
        with dest.open("x") as target:
            json.dump(data, target, separators=(",", ":"))
            target.write("\n")
    elif data != json.loads(dest.read_text()):
        raise SystemExit("Drive records differ")
    print("Replayed sharp source schedules and fixed-time readings.")
