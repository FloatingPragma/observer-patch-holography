"""First observations of hands present on write 55, from authenticated messages."""

import json
from pathlib import Path
import sys

import numpy as np

from ...chime import ports, sphere
from ...unison_loom import connection, reader
from ...unison_shuttle.current.read import layers
from ...unison_shuttle.cycles.paths import arrangements
from ...unison_spindle.law import STEP, FREQUENCIES, BASIS
from ...unison_weave.law import TEST, setup
from .. import law, window
from ..passage.audit import _tick
from ..route_hand import collect

HERE = Path(__file__).parent
PLAN = HERE / "PLAN.md"
ARCHIVE = "thread-one-write-162-large"
MANIFEST = collect.ROOTS[ARCHIVE]
PAD = 1e-6
TURN = 55
END = 75


def early(mesh, left, right):
    """Peel the first remaining visits instead of the last."""
    pos = np.zeros(mesh.n, int)
    i, j = mesh.pair.T
    while np.any(pos < 3):
        ready = np.flatnonzero((pos[i] == left) & (pos[j] == right))
        if not len(ready):
            raise ValueError("cyclic order")
        pos[mesh.pair[ready].ravel()] += 1
        yield ready


def split(hand, series):
    """Three root-of-unity probes or the three projected columns."""
    if series:
        axis = np.outer(ports.N[1], ports.N[1])
        z = np.exp(-2j * np.pi * np.arange(3) / 3)
        u = hand[:, :3, 0] @ axis
        out = hand.copy()
        out[:, :3, :] = u[:, :, None] + (hand[:, :3, :] - u[:, :, None]) * z
        out[:, 3:, :] *= z**2
        return out
    groups = [abs(FREQUENCIES - a) < 1e-8 for a in (0.0, 1.0, (3 + np.sqrt(5)) / 2)]
    if [g.sum() for g in groups] != [1, 2, 2]:
        raise ValueError("unexpected hand")
    return np.stack(
        [(BASIS[:, g] @ BASIS[:, g].conj().T @ hand[:, :, 0].T).T for g in groups],
        axis=2,
    )


def coefficients(info, tape, series):
    if "seed" in info or set(tape) != {"lo", "hi", "lab"} or info["passes"] != END:
        raise ValueError("wrong inputs")
    mesh, left, right, u, v, x = arrangements(info, tape["lab"])
    chart = connection.Mesh(info)
    axes = setup(info)[-1]
    if not np.array_equal(chart.ends, mesh.pair) or not np.array_equal(axes, mesh.port):
        raise ValueError("wrong chart")
    words = sphere._codes(info).reshape(mesh.n, END, 3)
    mask = law.trigger(words).T
    compare = tape["lo"] - tape["hi"]
    if np.any(compare == 0) or not np.array_equal(
        x, (u + v) // 2 + ((u + v) % 2) * (compare > 0)
    ):
        raise ValueError("bad split")
    hand = np.tile(reader.RESET[:, None], (mesh.n, 1, 3))
    clock = _tick(1) if series else STEP
    reported = []
    for im in range(END):
        t = im + 1
        if series:
            turn = reader.pulses(ports.H[mesh.port], compare[im] / np.sqrt(12))
        else:
            z = np.expm1(1j * np.sqrt(connection.S) * compare[im] / 2)[:, None, None]
            turn = np.eye(5) + z * ports.P[axes] + z.conj() * ports.Q[axes]
        if t == 1:
            link = turn.copy()
            electric = np.zeros_like(link)
        if t == TURN:
            tags = np.arange(mesh.n)
            hand = split(hand, series)
        else:
            hand = clock @ hand
        gain = x[im] - u[im]
        swap = ((u[im] + v[im]) % 2 == 1) & (gain != 0)
        for edges in (early if series else layers)(mesh, left[im], right[im]):
            i, j = mesh.pair[edges].T
            hand[i] = turn[edges] @ hand[i]
            hand[j] = reader.adjoint(turn[edges]) @ hand[j]
            moved = edges[swap[edges]]
            i, j = mesh.pair[moved].T
            hand[i], hand[j] = (
                reader.adjoint(link[moved]) @ hand[j],
                link[moved] @ hand[i],
            )
            if t >= TURN:
                tags[i], tags[j] = tags[j], tags[i]
        fire = mask[im]
        if t >= TURN:
            selected = np.where(fire & (tags >= 0))[0]
            if series:
                a = (
                    hand[selected, 0]
                    + np.where(selected[:, None] % 2, -1j, 1) * hand[selected, 3]
                )
                coeff = np.fft.ifft(a / np.sqrt(2), axis=1)
            else:
                coeff = np.einsum(
                    "ni,nij->nj", TEST[selected % 2].conj(), hand[selected]
                )
            reported.extend(
                ((t, int(j), int(tags[j])), c)
                for j, c in zip(selected, coeff, strict=True)
            )
            tags[fire] = -1
        hand[fire] = reader.RESET[:, None]
        if t < END:
            if series:
                _, grad = reader.loops_and_gradient(mesh, link)
                electric = electric + gain[:, None, None] * reader.Y - reader.H * grad
                link = link @ reader.drift(electric)
            else:
                link, electric = chart.step(link, electric, gain)
    if len({k[2] for k, _ in reported}) != len(reported):
        raise ValueError("reused hand")
    return reported


def discrepancy(a, b):
    """l1 distance of the probability Fourier coefficients."""

    def fourier(c):
        return np.outer(c, c.conj())

    terms = fourier(a) - fourier(b)
    return float(abs(terms.trace()) + 2 * abs(np.triu(terms, 1)).sum())


def backward(info, lab, outcomes):
    """Independent tag recovery from every active detector, through contact words."""
    words = sphere._codes(info).reshape(len(info["faces"]), END, 3)
    fired = law.trigger(words).T
    if not np.array_equal(fired, abs(outcomes[:END])):
        raise ValueError("missing active sign")
    arrivals = []
    for im, j in np.argwhere(fired):
        if im < TURN - 1:
            continue
        h = j
        for k in range(im, TURN - 2, -1):
            if k < im and fired[k, h]:
                break
            slot = 2
            while slot >= 0:
                w = int(words[h, k, slot])
                # Rewind an odd changed split from the output side.
                if (w // 3 % 3 + w % 3) % 2 and w // 3 % 3 != w // 27:
                    h0 = h
                    h = int(lab[k, h, slot])
                    slot = int(np.flatnonzero(lab[k, h] == h0).item())
                slot -= 1
        else:
            arrivals.append((im + 1, j, h))
    return arrivals


def report(base):
    if collect.archive.digest(base / "manifest.json") != collect.archive.digest(
        MANIFEST
    ):
        raise ValueError("archive")
    key = collect.ANCHOR
    record = json.loads(MANIFEST.read_bytes())["cases"][key]
    info, tape, signs, seal = collect.source(base, key, record)
    header, view = window.through(info, tape, END)
    native = coefficients(header, view, False)
    series = coefficients(header, view, True)
    if backward(header, view["lab"], signs) != [k for k, _ in native]:
        raise ValueError("different first releases")
    measurements = []
    for (k, a), (other, b) in zip(native, series, strict=True):
        if k != other:
            raise ValueError("lineage")
        bound = discrepancy(a, b)
        if not 0 <= bound <= PAD:
            raise ValueError("reader disagreement")
        t, j, home = k
        sign = int(signs[t - 1, j])
        if abs(sign) != 1:
            raise ValueError("no sign")
        measurements.append(
            [
                t,
                j,
                home,
                sign,
                *np.stack([a.real, a.imag], axis=1).round(13).ravel().tolist(),
                bound,
            ]
        )
    return dict(
        plan=collect.archive.digest(PLAN),
        archive=collect.archive.digest(MANIFEST),
        seal=seal,
        measurements=measurements,
    )


if __name__ == "__main__":
    print(json.dumps(report(Path(sys.argv[1])), separators=(",", ":")))
