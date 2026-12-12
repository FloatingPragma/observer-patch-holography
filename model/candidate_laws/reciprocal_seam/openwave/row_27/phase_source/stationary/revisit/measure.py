"""A second encounter of the circulating source with freely propagated light."""

import argparse
import json
from pathlib import Path

import numpy as np

from .....row_26.vacuum_release.resonant.modular.measure import (
    Detector,
    KAPPA,
    Modes,
    RING,
    Survey,
    WORDS,
    matches,
    meters,
    preparations,
    receipt,
    require,
    rim,
    swap_term,
)
from ......electric import CHARGE_THIRDS
from .....row_26.vacuum_release.band_drift.measure import clean

HERE = Path(__file__).resolve().parent
PORTS = (5, 155)
START, STOP, FINAL = 8, 16, 48
TIMES = np.arange(FINAL + 1)
SCALE = 10**13
NAMES = ("ordinary", "same_weak_light", "same_work")


def turn(det):
    """A neutral auxiliary outside the source. Its tag returns to its own place."""
    star = {261: 5, 263: 1, 269: 2, 306: 3}
    loop = [a for a, _ in rim(det.s, PORTS[0])]
    require(set(det.s.g[261]) == set(star) - {261}, "Compact tag")
    require(not (set(star) | set(loop)) & set(RING), "Overlap")
    require(not set(star) & set(loop) and 262 in det.s.g[263], "Tag hinge")
    j = loop.index(262)
    walk = [263] + loop[j:] + loop[:j] + [262, 263]
    stock, electric = dict(star), np.zeros(det.ch.S)
    for a, b in zip(walk, walk[1:]):
        require(b in det.s.g[a], "Not a seam")
        move = swap_term(stock.get(a, 0), stock.get(b, 0))
        stock[a], stock[b] = move.left, move.right
        electric[det.idx[tuple(sorted((a, b)))]] += np.sign(b - a) * move.flux
    require({i: v for i, v in stock.items() if v} == star, "Stock retained")
    drive = det.ch.C[:, det.faces[PORTS[0]]].toarray().ravel()
    orientation = int(np.sign(electric @ drive))
    require(abs(orientation) == 1, "Zero turn")
    np.testing.assert_array_equal(orientation * electric, drive)
    return drive, list(map(int, walk[::orientation]))


def populations(det, modes):
    """The original neutral ring with the same minimum field in each word."""
    cache = {}

    def energy(w):
        if w not in cache:
            charge = np.zeros(det.ch.owners)
            charge[list(RING)] = w
            require(sum(w) == 0, "Neutrality")
            # The auxiliary gradient has support on its three edges.
            # Its cross term against the ring minimum vanishes at its centre.
            cache[w] = charge[1:] @ modes.solve.solve(charge[1:])
        return cache[w]

    words = [tuple(CHARGE_THIRDS[w.get(i, 0)] for i in RING) for w in WORDS]
    np.testing.assert_allclose(
        [energy(w) for w in words], energy(words[0]), rtol=0, atol=1e-10
    )
    return words, energy


def arms(det, modes, d, drive, gates, readers):
    """Raw field expectation from all coherent alternatives, and its derivative.

    Displacements are in the interaction picture. Keep each final word and
    every radiative outcome. Sum over the ten input words only after the paths
    have been resolved into equal final material sectors.
    """
    words, energy = populations(det, modes)
    paths = [(i, w, 1, np.zeros_like(d, dtype=complex)) for i, w in enumerate(words)]
    for tick, end in zip(gates, gates[1:] + (FINAL,)):
        step = np.exp(1j * tick * modes.theta)
        after = []
        for i, w, c, z in paths:
            for move in (False, True):
                out = (w[1], w[0], *w[2:]) if move else w
                delta = (out[0] - w[0]) * d * step
                angle = np.vdot(z, delta).imag - (end - tick) * energy(out) / (
                    6 * KAPPA
                )
                gain = (1j if move else 1) * np.exp(1j * angle) / np.sqrt(2)
                after.append((i, out, c * gain, z + delta))
        paths = after
    src, word, amp, z = zip(*paths)
    src, word, amp, z = map(np.asarray, (src, word, amp, z))
    gram = z.conj() @ z.T
    half = np.diag(gram).real / 2
    weight = np.exp(gram - half[:, None] - half)
    weight *= amp[:, None].conj() * amp
    weight *= (word[:, None] == word).all(axis=2)
    # A common displacement of the input conjugates each path product.
    angle = 2 * (z @ drive).imag
    diff = angle[None, :] - angle[:, None]
    # B_f after c2 propagation is the imaginary quadrature of each mode.
    rot = np.exp(-1j * np.outer(TIMES, modes.theta))
    p = np.stack([(z * reader) @ rot.T for reader in readers])
    free = np.stack([(reader * drive) @ rot.T for reader in readers]).imag

    prior = arms(det, modes, d, drive, gates[:-1], readers) if len(gates) > 1 else None

    def read(rho, strength=None):
        h = weight * rho[src[None, :], src[:, None]]
        if strength is None:
            h = h * (1j * diff)
            direct = free
        else:
            h = h * np.exp(1j * strength * diff)
            direct = free * strength
        # The conjugate term in the field quadrature is implicit here.
        result = direct + (h.sum(axis=0) @ p).imag
        # Only histories through the observer's appointment can influence it.
        before = direct if prior is None else prior(rho, strength)
        result[:, : gates[-1]] = before[:, : gates[-1]]
        return result

    return read


def pilots(det, kick, drive):
    e = np.column_stack((kick, drive))
    b = np.zeros((det.ch.F, 2))
    out = []
    for _ in TIMES:
        out.append(b[[det.faces[f] for f in PORTS]])
        det.step.step(e, b)
    return np.asarray(out).transpose(2, 1, 0)


def forecast(x, g, loss, gates, strength=None):
    """Derived separately by eliminating the outgoing material records."""
    q = np.array([1, 4])
    weight = q * np.asarray(x)
    sine = (lambda v: v) if strength is None else (lambda v: np.sin(strength * v))
    first = q * g[0, gates[0]] / KAPPA
    j = [weight @ sine(first) / 2]
    if len(gates) == 2:
        last = q * g[0, gates[1]] / KAPPA
        returned = np.exp(-loss * q**2)
        j.append(weight @ (sine(last) - returned * sine(2 * first - last)) / 4 - j[0])
    signal = np.zeros_like(g)
    for a, t in zip(j, gates):
        signal[:, t:] += a * g[:, : FINAL + 1 - t]
    return signal, j


def phase(data):
    """Relative phase of two traces at the earlier two-mode frequency."""
    pilot = np.exp(-1j * np.arccos(2 / 3) * TIMES)
    a = data @ pilot
    require(np.min(abs(a)) > 1e-3, "Unresolved phase")
    return np.angle(a * a[0].conj()), abs(a[0])


def invert(field, g, loss, strength):
    # Read only two face-5 endpoints. Predict the entire other trace.
    times = [STOP, STOP + START]
    columns = np.stack(
        [forecast(row, g, loss, (START, STOP), strength)[0] for row in np.eye(2)]
    )
    inverse = np.linalg.inv(columns[:, 0, times].T)
    observed = field - field[:1]
    inferred = observed[:, 0, times] @ inverse.T
    prediction = inferred @ columns[:, 1]
    return dict(
        delta_work=(-2.5 * inferred.sum(1)).tolist(),
        gain=float(np.abs(-2.5 * inverse.sum(0)).sum()),
        held_error=float(np.max(abs(prediction - observed[:, 1]))),
    )


def experiment():
    det = Detector(Survey(4))
    run = receipt(det.s)
    modes = Modes(det)
    _, transfers, kicks, disp = meters(det.s, det, modes)
    drive, walk = turn(det)
    kick, d = kicks[:, 0], disp[0]
    launch = (det.ch.C.T @ drive) @ modes.faces / modes.factor
    readers = modes.faces[[det.faces[f] for f in PORTS]] * modes.factor / modes.omega
    g, base = pilots(det, kick, drive)
    old = json.loads(
        (
            HERE.parents[3] / "row_26/vacuum_release/resonant/modular/readings.json"
        ).read_text()
    )
    require(old["run"]["manifest_sha256"] == run["manifest_sha256"], "Manifest")
    loss = float(
        np.linalg.norm(d * (np.exp(1j * (STOP - START) * modes.theta) - 1)) ** 2
    )
    prep = dict(preparations(transfers.sum(0)))
    x = np.array(
        [np.einsum("qij,ji->q", transfers[0], prep[name]).real for name in NAMES]
    )
    np.testing.assert_allclose(
        5 * x, [old["rows"][k]["sum_currents"] for k in NAMES], atol=2e-10
    )
    records = {}
    for gates in ((START,), (STOP,), (START, STOP)):
        read = arms(det, modes, d, launch, gates, readers)
        block = {}
        for key, strength in (("weak", None), ("turn", 1.0)):
            field = np.stack([read(prep[name], strength) for name in NAMES])
            theory = [forecast(a, g, loss, gates, strength) for a in x]
            np.testing.assert_allclose(
                field - field[0], [z[0] for z in theory], atol=3e-13, rtol=0
            )
            if key == "weak":
                h = 1 / 64
                for i, name in enumerate(NAMES):

                    def centred(u):
                        return (read(prep[name], u) - read(prep[name], -u)) / (2 * u)

                    np.testing.assert_allclose(
                        (4 * centred(h) - centred(2 * h)) / 3,
                        field[i],
                        atol=3e-13,
                        rtol=0,
                    )
            binned = np.rint(field * SCALE).astype(np.int64)
            phases, amplitude = phase(binned / SCALE)
            block[key] = dict(
                bins=binned.tolist(),
                increments=np.array([z[1] for z in theory]).tolist(),
                phase=phases.tolist(),
                reference_amplitude=amplitude.tolist(),
            )
            if len(gates) == 2:
                recovery = invert(binned / SCALE, g, loss, strength)
                np.testing.assert_allclose(
                    recovery["delta_work"], -2.5 * x.sum(1), rtol=0, atol=1e-8
                )
                require(recovery["held_error"] < 3e-13, "Held receiver")
                block[key]["recovery"] = recovery
        records[str(gates)] = block
    return dict(
        run=run,
        ldc=det.digests,
        gates=[START, STOP],
        final=FINAL,
        loss=loss,
        receiver=list(PORTS),
        launch=walk,
        order=list(NAMES),
        scale=SCALE,
        edge_x=x.tolist(),
        pilot=g.tolist(),
        blank=base.tolist(),
        records=records,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    result = clean(experiment())
    if parser.parse_args().verify:
        require(matches(HERE / "readings.json", result), "Revisit readings changed")
        print("Verified two isolated gates and their coherent combination.")
    else:
        print(json.dumps(result, indent=2))
