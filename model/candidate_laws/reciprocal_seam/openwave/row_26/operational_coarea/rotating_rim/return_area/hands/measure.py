"""Passive quadratures on the accepted birth and on its first balancing colour."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np

from .......electric import swap_term
from ..all_offers import CHARGE, balance, neighbourhood, repair_terms, rest_tree, source
from ..listen import PRECISION, THRESHOLD
from ..pulse import collider, loop, matches, release

HERE = Path(__file__).resolve().parent
SCALE = 10**12


def supports(ch, home, peers, outer, mask):
    """Keep every accepted letter, including the tree outside the six witnesses."""
    paths = rest_tree(ch, home, peers)
    first = mask.index(0)
    active = (home, peers[first])
    close = mask.index(1) if any(mask) else None
    exits = repair_terms(6, 0, Q(-3, 2))
    assert len(exits) == 4
    assert Counter((t.left, t.right, t.flux, Q(t.amplitude)) for t in exits) == {
        (4, 5, Q(3, 2), Q(1, 2)): 2,
        (5, 4, Q(-3, 2), Q(-1, 2)): 2,
    }
    assert len({(t.collar, t.left) for t in exits}) == 4
    index = {
        (int(a), int(b)): j
        for j, (a, b) in enumerate(zip(ch.seam_a, ch.seam_b, strict=True))
    }
    ledgers = []
    stocks = []
    words = []
    for b, c in product(range(7), repeat=2):
        word = (0, b, c)
        if not repair_terms(6, word[first])[0].collar:
            continue
        sites, bonds = source(home, peers, outer, close, word)
        field, charges = balance(home, peers, paths, sites, bonds)
        labels = [sites.get(i, 1 if charges.get(i) else 4) for i in range(ch.owners)]
        assert [labels[i] for i in (0, 16)] == [1, 4]
        if mask[0]:
            y = peers[0]
            assert all(swap_term(labels[y], labels[d]).flux == 0 for d in outer[y])
        electric = np.zeros(ch.S)
        for (a, d), v in field.items():
            electric[index[min(a, d), max(a, d)]] = v if a < d else -v
        # Left word at the birth has the lower at X and the centred link at −3/2.
        labels[home], labels[peers[first]] = 5, 4
        q = np.zeros(ch.owners)
        np.add.at(q, ch.seam_a, electric)
        np.add.at(q, ch.seam_b, -electric)
        np.testing.assert_array_equal(q, [CHARGE[j] for j in labels])
        ledgers.append(electric)
        stocks.append(labels)
        words.append((b, c))
    assert len(words) == (7 if mask[0] else 49)
    return active, index, stocks, words, np.stack(ledgers)


def lines(ch, active, idx, stocks):
    """Exchange the actual endpoint stocks by conjugating the final swap."""
    a, b = active
    j = idx[min(a, b), max(a, b)]
    paths = [[a, b]]

    def faces():
        options = sorted(ch.C.getrow(j).indices)
        if a:
            return options
        return sorted(options, key=lambda f: len(loop(ch, f)))[:1]

    for f in faces():
        edges = {tuple(sorted((u, v))) for u, v, _ in loop(ch, f)}
        edges.remove(tuple(sorted((a, b))))
        path = [a]
        while edges:
            (other,) = [u + v - path[-1] for u, v in edges if path[-1] in (u, v)]
            edges.remove(tuple(sorted((other, path[-1]))))
            path.append(other)
        assert path[-1] == b
        paths.append(path)
    assert len(paths) == 3 if a else len(paths) in (1, 2)
    currents = []
    for path in paths:
        steps = list(zip(path[:-1], path[1:], strict=True))
        values = []
        for labels in stocks:
            shifts = np.zeros(ch.S)
            points = labels.copy()
            for u, v in [*steps, *reversed(steps[:-1])]:
                result = swap_term(points[u], points[v])
                points[u], points[v] = result.left, result.right
                shifts[idx[min(u, v), max(u, v)]] += result.flux * (1 if u < v else -1)
            points[a], points[b] = points[b], points[a]
            assert points == labels
            values.append(shifts)
        assert np.all(np.array(values) == values[0])
        currents.append(values[0])
    return paths, np.stack(currents)


def mark(ch, stepper, kick, owner):
    """Paired blanks omit just the second tag, or both tags."""
    e = np.column_stack([np.zeros(ch.S), kick, kick])
    b = np.zeros((ch.F, 3))
    _, ports, signs = ch.outward(owner)
    step = stepper(ch)
    times = []
    for j in range(65):
        if j == 1:
            e[:, 2] -= kick
        step.step(e, b)
        i = len(times)
        raw = (e[ports, i + 1] - e[ports, i]) * signs * (1 - 2 * i)
        signal = np.rint(raw * PRECISION).astype(int)
        if max(abs(signal)) > THRESHOLD:
            times.append((j + 1, signal.tolist()))
            if len(times) == 2:
                break
    assert len(times) == 2 and times[0][0] + 1 == times[1][0]
    assert times[0][1] == times[1][1]
    return times


class Modes:
    """Transverse oscillators of c2–c5. The other directions carry c4 phase."""

    def __init__(self, ch):
        root = np.sqrt(ch.area())
        a = ch.C.toarray() / root[None, :]
        lam, v = np.linalg.eigh(a.T @ a)
        assert abs(lam[0]) < 1e-10 < lam[1] and lam[-1] <= 9 + 1e-10
        lam = lam[1:]
        u = a @ v[:, 1:] / np.sqrt(lam)
        omega = np.sqrt(lam * (1 - lam / 36))
        self.rotation = 1 - lam / 18 - 1j * omega / 3
        self.displace = u / np.sqrt(36 * omega)
        self.long = np.eye(ch.S) - u @ u.T
        self.variance = 9 * u**2 @ (lam / omega)
        np.testing.assert_allclose(self.long @ a, 0, atol=1e-11)


def phases(modes, left, routes, kick, arrivals):
    """Follow both paths and both pulses, without using any electric forecast."""
    right = left + routes[0]

    def en(e):
        return ((e @ modes.long) ** 2).sum(axis=1) / 108

    gap = en(right) - en(left)
    end = routes @ modes.displace
    answers = []
    for sign in (-1, 1):
        beam = sign * (kick @ modes.displace)
        a = (left @ modes.displace).astype(complex)
        b = (right @ modes.displace).astype(complex)
        phase = np.zeros(len(left))
        marks = []
        for j in range(arrivals[-1]):
            if j < 2:
                pulse = (1 - 2 * j) * beam
                phase -= (b - a).imag @ pulse
                a += pulse
                b += pulse
            a *= modes.rotation
            b *= modes.rotation
            phase -= gap
            if j + 1 in arrivals:
                columns = []
                for h in end:
                    u = a + h
                    vis = np.exp(-0.5 * (abs(b - u) ** 2).sum(axis=1))
                    angle = phase + a.imag @ h + (u.conj() * b).sum(axis=1).imag
                    near, far = np.split(angle, 2)
                    assert np.max(abs(near - far)) < np.pi / 2
                    columns.append(vis * np.exp(1j * angle))
                marks.append(np.stack(columns, axis=-1))
        answers.append(marks)
    return np.array(answers)


def hand(ch, step, modes, lineset, raw, photons, other):
    paths, routes = lineset
    reader = paths[0][0]
    # Both hands run. The unread opposite orientations remain orthogonal.
    start = np.concatenate([raw, raw + other])
    mid = raw + (routes[0] + other) / 2
    np.testing.assert_allclose((routes - routes[0]) @ modes.long, 0, atol=1e-11)
    readings = []
    for kick in photons:
        event = mark(ch, step, kick, reader)
        a, b = [t[0] for t in event]
        z = phases(modes, start, routes, kick, (a, b))
        if reader:
            z = -z  # Initial singlet sign. The reference split uses zero phase.
        unattended = z[:, :, : len(raw)]
        opposite = z[:, :, len(raw) :]
        assert np.min((unattended * opposite.conj()).real) > 0
        z = (unattended + opposite) / 2
        backreaction = float(np.max(abs(z - unattended)))
        # Independent meter. Average over the two pulse signs and both arms.
        # Their time-dependent field mean follows the launch-free c2 update.
        s = step(ch)
        e = mid.T.copy()
        field = np.zeros((ch.F, len(raw)))
        for _ in range(a):
            s.step(e, field)
        meter = e.T @ routes.T
        assert np.max(abs(meter / 54)) < np.pi / 2
        # Retain signed quadratures, no visibility or stock postselection.
        counts = np.rint(SCALE * np.stack([z.real, z.imag], axis=-1)).astype(np.int64)
        x = (counts[..., 0] + 1j * counts[..., 1]) / SCALE
        phase = np.angle((x[:, 1] * x[:, 0].conj()).prod(axis=0)) / 2
        assert np.min(abs(x)) > 0.01
        np.testing.assert_allclose(phase, -meter / 54, rtol=0, atol=1e-9)
        readings.append(
            dict(
                event=event,
                other_hand_contrast=round(backreaction, 12),
                quadratures=counts.transpose((2, 3, 0, 1, 4)).tolist(),
                meter=np.rint(meter * SCALE).astype(np.int64).tolist(),
                phase=np.rint(phase * SCALE).astype(np.int64).tolist(),
            )
        )
    return dict(routes=paths, flashes=readings)


def transfer(ch, modes, edge, y, raw, write):
    """Subtract the same-mask electric variance on Y's incident contacts."""
    _, ports, _ = ch.outward(y)
    offset = float(modes.variance[ports].sum() / 18)
    field = np.vstack([raw, raw + write])
    energy = (field[:, ports] ** 2 + modes.variance[ports]).sum(axis=1) / 18
    if edge[1] == y:
        # Singlet and two external mean odd probabilities of one quarter.
        contact = 1 + 2 / 4
        assert len(ports) == 3
    else:
        contact = 2 * (8 + 1 / 2)
        assert len(ports) == 2
    bill = (energy - offset).reshape(2, len(raw)).mean(axis=0) + contact
    np.testing.assert_allclose(
        bill, 27 / 16 if edge[1] == y else 17, rtol=0, atol=1e-11
    )
    return dict(vacuum_offset=round(offset, 12), work=round(float(bill[0]), 12))


def calculate():
    src = (HERE.parent / "listen.json").read_bytes()
    listen = json.loads(src)
    pulse = json.loads((HERE.parent / "pulses.json").read_bytes())
    build, step, digests = collider()
    assert digests == pulse["collider"] and listen["manifests"] == pulse["manifests"]
    cases = []
    for panel in listen["panels"]:
        home = panel["home"]
        w, peers = release({59: 1, 22: 2}[home], home)
        if panel["full"]:
            w["enrolled"][:] = True
        outer = neighbourhood(w, home, peers)
        for trial in panel["rows"]:
            if not all(trial["heard"]):
                continue
            mask = trial["mask"]
            e = w["enrolled"].copy()
            for i, j in enumerate(w["peers"][home]):
                e[home, i] = e[j, w["back"][home, i]] = not mask[peers.index(j)]
            ch = build(w | dict(enrolled=e), observer=home)
            m = Modes(ch)
            edge, idx, stocks, words, raw = supports(ch, home, peers, outer, mask)
            fp = {loop(ch, j): j for j in range(ch.F)}
            photons = [
                ch.C[:, fp[tuple(map(tuple, f))]].toarray().ravel()
                for f in panel["signals"]
            ]
            birth = lines(ch, edge, idx, stocks)
            colour = lines(ch, (0, 16), idx, stocks)
            x = hand(ch, step, m, birth, raw, photons, colour[1][0])
            far = hand(ch, step, m, colour, raw, photons, birth[1][0])
            work = transfer(ch, m, edge, peers[0], raw, birth[1][0])
            for i, t in enumerate(x["flashes"]):
                obs = trial["answers"][0]
                j = next(
                    j
                    for j, v in enumerate(obs["ticks"])
                    if max(map(abs, v[i])) > THRESHOLD
                )
                assert t["event"][0] == (j + 1, obs["ticks"][j][i])
            cases.append(
                dict(
                    home=home,
                    peers=peers,
                    full=panel["full"],
                    mask=mask,
                    words=words,
                    x=x,
                    reference=far,
                    at_y=work,
                )
            )
    return dict(
        scale=SCALE,
        source_sha256=sha256(src).hexdigest(),
        release=listen["release"],
        manifests=listen["manifests"],
        journals=pulse["journals"],
        collider=digests,
        cases=cases,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    result = calculate()
    if parser.parse_args().verify:
        assert matches(HERE / "readings.json", result)
        print("Verified the birth and compensator hands on every accepted word.")
    else:
        print(json.dumps(result, separators=(",", ":")))
