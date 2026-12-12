"""One exchange exposure at a neutral source between two exterior stations."""

import argparse
import json
from pathlib import Path

import numpy as np

from ....electric import swap_term
from ...receipts import matches
from ...row_26.vacuum_release.composite.measure import ETA, Z
from ...row_26.vacuum_release.composite.sample import spoke
from ..pentagon_light.measure import Detector, KAPPA, Survey, receipt, require, rim
from ..pentagon_light.return_clock.path import Modes, pulse, route

HERE = Path(__file__).resolve().parent
FACES = (9, 429)
GATE = 12
SPAN = 24
SCALE = 10**13


def rounds(x):
    return np.rint(SCALE * x).astype(np.int64)


def instruments(det):
    """Column e is the outward colour exchange, written in Collider orientation."""
    edges = spoke(det.s.g, 0)
    kicks = np.zeros((det.ch.S, len(edges)))
    for j, (a, b) in enumerate(edges):
        t = swap_term(j // 2 + 1, 0)
        require(t.left == 0 and t.flux == -1, "Unexpected colour exchange")
        kicks[det.idx[tuple(sorted((a, b)))], j] = t.flux * np.sign(b - a)
    for f in FACES:
        ring, lower = route(det, f)
        group = set(map(int, det.s.g[lower]))
        require(
            group & set(ring) == {ring[0]} and lower not in ring,
            "Tour overlaps a second stock",
        )
        require(
            not (group | {lower}) & {a for edge in edges for a in edge},
            "Source overlap",
        )
        # The transmitter's initial field is a gradient supported on
        # the three edges at the lower. Both tours restore all stocks.
        forward = pulse(det, f, 1, False, -1)[1]
        backward = pulse(det, f, 1, False, 1)[1]
        require(not np.any(forward + backward), "Tour control")
    drive = det.ch.C[:, [det.faces[f] for f in FACES]].toarray().astype(float)
    return edges, kicks, drive


def pilots(det, writes, duration):
    """Measured field B after each unit write. The second index selects station."""
    E = writes.copy()
    B = np.zeros((det.ch.F, E.shape[1]))
    ports = [det.faces[f] for f in FACES]
    readings = [B[ports]]
    for _ in range(duration):
        det.step.step(E, B)
        readings.append(B[ports])
    return np.array(readings)


def overlap(modes, d, longitudinal, drive, launch, gate):
    """<exchanged central arm | exit arm> at the gate, including the light tour."""
    rot = np.exp(-1j * launch * modes.theta)
    end = np.exp(-1j * (gate - launch) * modes.theta)
    # The tour hits a radiating exit but a quiet central arm.
    phase = -gate * longitudinal / (6 * KAPPA) - (d * rot).imag @ drive
    away = (d * rot + drive) * end
    home = drive * end
    # Exchange on the central arm in the inner product. The two outgoing
    # longitudinal fields then agree, and no oscillator is selected.
    phase += d @ home.imag
    moved = home + d
    phase += np.sum((moved.conj() * away).imag, axis=1)
    return np.exp(-0.5 * np.sum(abs(away - moved) ** 2, axis=1) + 1j * phase)


def readings(z, sign, angle, copy=False):
    """Odd energy and extra probability for the colour to leave, per exit."""
    ab = 0 if copy else sign * ETA / Z
    odd = (1 - ETA**2 / Z) / 2 - ab * z.real
    # One sibling exit already emptied the contact. The other four
    # alternatives can exchange but have no partner amplitude.
    c, s = np.cos(angle / 2), np.sin(angle / 2)
    p = (c * c * ETA**2 + s * s * (1 + 4 * ETA**2)) / Z + 2 * c * s * ab * z.imag
    return odd, p - ETA**2 / Z


def predict(energy, inward, outward):
    """Only zero-light odd readings and outbound unit-write pilots enter here."""
    return -np.mean(energy * np.sin(inward / KAPPA) * outward)


def reflect(s, edges):
    """Extend one reflected triangle to a certified symmetry of the whole chart."""
    perm = {0: 0, 1: 2, 2: 1}
    frontier = [(0, 1), (0, 2)]
    while frontier:
        a, b = frontier.pop()
        x, y = perm[a], perm[b]
        both = set(s.dual[a]).intersection(s.dual[b])
        fresh = both - perm.keys()
        if fresh:
            (c,) = fresh
            (u,) = set(s.dual[x]).intersection(s.dual[y]) - {
                perm[j] for j in both if j in perm
            }
            perm[c] = u
            frontier.extend([(a, c), (b, c)])
    require(
        set(perm.values()) == set(s.dual) and all(perm[perm[f]] == f for f in s.dual),
        "Reflection",
    )
    owners = {frozenset(f): int(a) for a, f in s.faces.items()}
    owner = {int(a): owners[frozenset(perm[i] for i in f)] for a, f in s.faces.items()}
    require(
        all(owner[b] in s.g[owner[a]] for a, b in s.full.seams), "Unmatched contact"
    )
    require(owner[0] == 0 and perm[9] == 9, "Changed axis")
    swaps = [edges.index((owner[a], owner[b])) for a, b in edges]
    return dict(swaps=swaps, reflected_receiver=perm[429])


def experiment():
    det = Detector(Survey(4))
    reg = receipt(det.s)
    edges, kicks, drive = instruments(det)
    sym = reflect(det.s, edges)
    sign_flip = np.array([1, -1, 1, -1, 1, -1])
    require(all(sign_flip[sym["swaps"]] == -sign_flip), "Not opposite")
    modes = Modes(det)
    pilots0 = pilots(det, kicks, SPAN)
    area = det.ch.area("corners")[[det.faces[f] for f in FACES]]
    require(all(area == 1), "Station normalization")
    pilot = rounds(pilots0)
    blank = pilots(det, drive, SPAN)

    def vector(k):
        return ((det.ch.C.T @ k).T @ modes.faces) / modes.factor

    d, inp = vector(kicks), vector(drive)
    projected = modes.D.T @ modes.solve.solve(modes.D @ kicks)
    # The central minimum is zero on the exits. The exit cost is
    # therefore just the squared longitudinal norm of each write.
    cost = np.sum(projected**2, axis=0)
    base = overlap(modes, d, cost, 0 * inp[0], 0, GATE)
    dark = np.stack([readings(base, s, 0)[0] for s in (-1, 1)])
    energy = rounds(dark)
    gap = (energy[0] - energy[1]) / SCALE
    matrix = {}
    for launch in (0, 4, 8, 12):
        lag = GATE - launch
        seq = []
        for a in range(2):
            b = 1 - a
            z = [overlap(modes, d, cost, r * inp[a], launch, GATE) for r in (1, -1)]

            def flux(angle, copy=False, pattern=1):
                # Difference from the same parked source with the same signed light.
                change = np.stack(
                    [
                        readings(v, s * pattern, angle, copy)[1]
                        for s in (-1, 1)
                        for v in z
                    ]
                )
                return pilots(det, kicks @ change.T / 6, SPAN - lag)[-1, b]

            remote = rounds(flux(np.pi / 2))
            parked = rounds(flux(0))
            single = []
            for j in range(6):
                # Reverse just this sign in the high/low comparison.
                pattern = np.ones(6)
                pattern[j] = -1
                change = np.stack(
                    [readings(v, s * pattern, np.pi / 2)[1] for s in (-1, 1) for v in z]
                )
                single.append(kicks @ change.T / 6)
            alt = rounds(pilots(det, np.hstack(single), SPAN - lag)[-1, b]).reshape(
                6, 4
            )
            changed = rounds(flux(np.pi / 2, pattern=sign_flip))
            copied = rounds(flux(np.pi / 2, True))

            def contrast(out):
                return (out[0] - out[1] - out[2] + out[3]) / (2 * SCALE)

            require(contrast(copied) == contrast(parked) == 0, "Control")
            incoming, outgoing = pilot[lag, a] / SCALE, pilot[SPAN - lag, b] / SCALE
            for j, r in enumerate(alt):
                w = gap.copy()
                w[j] *= -1
                require(
                    abs(predict(w, incoming, outgoing) - contrast(r)) < 1.1e-13,
                    "Single exit",
                )
            oracle = predict(gap, incoming, outgoing)
            require(
                abs(oracle - contrast(remote)) < 1.1e-13, "Failed optical prediction"
            )
            same = predict(gap * sign_flip, incoming, outgoing)
            require(abs(same - contrast(changed)) < 1.1e-13, "Equal-energy prediction")
            seq.append(
                dict(
                    sender=FACES[a],
                    receiver=FACES[b],
                    unscattered=int(rounds(blank[SPAN, b, a])),
                    four_means=remote.tolist(),
                    one_flip=alt.tolist(),
                    mirror_means=changed.tolist(),
                    mirror_signal=float(contrast(changed)),
                    copied=copied.tolist(),
                    parked=parked.tolist(),
                    prediction=float(f"{oracle:.10g}"),
                    signal=float(contrast(remote)),
                )
            )
        matrix[str(launch)] = seq
    return dict(
        run=reg,
        symmetry=sym,
        collider=det.digests,
        exits=edges,
        stations={str(f): rim(det.s, f) for f in FACES},
        gate=GATE,
        span=SPAN,
        scale=SCALE,
        dark_odd=energy.tolist(),
        pilots=pilot.tolist(),
        trials=matrix,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    result = experiment()
    if p.parse_args().verify:
        require(matches(HERE / "readings.json", result), "Changed receipt")
        print("Verified exchange energy, pilots and two-way optical transfer.")
    else:
        print(json.dumps(result, indent=2))
