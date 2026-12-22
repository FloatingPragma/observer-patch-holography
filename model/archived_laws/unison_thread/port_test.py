"""Read the twelve fixed directions on Thread's archived release settings."""

from hashlib import sha256
import json
from math import fsum, log
from pathlib import Path

import numpy as np

from ..chime import ports
from ..unison_loom import connection, reader as field
from ..unison_shuttle.current.read import layers
from ..unison_shuttle.cycles.paths import arrangements
from ..unison_spindle.law import STEP
from ..unison_weave.law import TEST
from . import run

HERE = Path(__file__).parent
KEY = "L3-1503001"
PAD = 1e-7
LIMIT = log(1200)


def paths(info, tape, native=False):
    """Propagate a basis through all contacts. Split each retained path once."""
    mesh, left, right, a, b, out = arrangements(info, tape["lab"])
    alternate = connection.Mesh(info) if native else None
    n = mesh.n
    tag = np.arange(n)
    whole = np.tile(np.eye(5, dtype=complex), (n, 1, 1))
    before = whole.copy()
    moves = np.zeros(n, int)
    last = np.zeros(n, int)
    ambiguous = np.zeros(n, bool)
    for t in range(22):
        z = np.sqrt(field.S) * (tape["lo"][t] - tape["hi"][t]) / 2
        turn = field.pulses(ports.H[mesh.port], z)
        if t == 0:
            link = turn.copy()
            if native:
                c = np.expm1(1j * z)[:, None, None]
                link = (
                    np.eye(5) + c * ports.P[mesh.port] + c.conj() * ports.Q[mesh.port]
                )
            E = np.zeros_like(link)
        whole = STEP @ whole
        gain = out[t] - a[t]
        moved = np.zeros(n, bool)
        done = np.zeros(n, bool)
        for e in layers(mesh, left[t], right[t]):
            i, j = mesh.pair[e].T
            u, v = a[t, e] - 1, b[t, e] - 1
            for marking, condition in [(done, u * v == -1), (ambiguous, u * v == 1)]:
                marking[tag[i[condition]]] = marking[tag[j[condition]]] = True
            whole[i] = turn[e] @ whole[i]
            whole[j] = field.adjoint(turn[e]) @ whole[j]
            swap = ((u + v) % 2 == 1) & (gain[e] != 0)
            moved[tag[np.where(u != 0, i, j)[swap]]] = True
            x, y = i[swap], j[swap]
            cross = link[e[swap]]
            whole[x], whole[y] = field.adjoint(cross) @ whole[y], cross @ whole[x]
            tag[x], tag[y] = tag[y], tag[x]
        for j in np.flatnonzero(done[tag] & (moves[tag] >= 2)):
            k = tag[j]
            index = (
                int(k),
                info["initial_loads"][k] - 1,
                t + 1,
                int(j),
                int(moves[k]),
                bool(ambiguous[k]),
            )
            detector = TEST[j % 2].conj()
            total = detector @ whole[j]
            # All five-mode operations are unitary. The cut excludes this write.
            yield (
                index,
                int(last[k]),
                (
                    (total, field.RESET),
                    (total @ field.adjoint(before[k]), before[k] @ field.RESET),
                    (detector, whole[j] @ field.RESET),
                ),
            )
        active = moved & ~done
        moves[active] += 1
        last[active] = t + 1
        before[tag[active[tag]]] = whole[active[tag]]
        if native:
            link, E = alternate.step(link, E, gain)
        else:
            _, grad = field.loops_and_gradient(mesh, link)
            E += gain[:, None, None] * field.Y - field.H * grad
            link = link @ field.drift(E)


def response(b, x):
    amplitude = np.sum(b * x, axis=1)
    p = abs(amplitude) ** 2

    def projected(g):
        return np.einsum("ni,sij,nj->ns", b, g, x)

    first, second = projected(ports.P), projected(ports.Q)
    q = (
        abs(first) ** 2
        + abs(second) ** 2
        + abs(amplitude[:, None] - first - second) ** 2
    )
    J = 2 * (amplitude[:, None].conj() * projected(1j * ports.H)).real
    return p, q, J


def design(b, x):
    p, _, J = response(b, x)

    def sv(matrix):
        return dict(
            rank=int(np.linalg.matrix_rank(matrix)),
            singular=np.linalg.svd(matrix, compute_uv=False).tolist(),
        )

    h = 2**-16

    def sample(t):
        rotations = np.array([ports.pulse(i, t) for i in range(12)])
        return abs(np.einsum("ni,sij,nj->ns", b, rotations, x)) ** 2

    error = float(np.max(abs((sample(h) - sample(-h)) / (2 * h) - J)))
    if error > 1e-8:
        raise ArithmeticError("directional check")
    weighted = J / np.sqrt(p * (1 - p))[:, None]
    return dict(raw=sv(J), fisher_factor=sv(weighted), difference_error=error)


def report():
    info, tape, signs, seals = run.receive(KEY, 0, root=HERE / "phase")
    source = (HERE / "phase.json").read_bytes()
    case = json.loads(source)["cases"][KEY]
    assert case["active"] == seals[0]["active_sha256"] and case["checked"]
    rows = [r for r in case["releases"] if r["moves"] >= 2]
    keys = ("origin", "q", "t", "j", "moves", "ambiguous")
    idx = [tuple(r[k] for k in keys) for r in rows]
    assert len(set(idx)) == len(rows) == 150
    p = np.array([r["p"] for r in rows])

    def extract(native):
        labels, last, settings = zip(*paths(info, tape, native))
        assert list(labels) == idx and all(
            0 < r < k[2] for r, k in zip(last, idx, strict=True)
        )
        # A reset here must also reproduce the earlier independent
        # reset forecast, a check that identifies the moving close.
        reset = abs(np.array(settings)[:, 1, 0] @ field.RESET) ** 2
        np.testing.assert_allclose(reset, [r["reset"] for r in rows], rtol=0, atol=PAD)
        return last, np.array(settings)

    last, settings = extract(False)
    check, alt = extract(True)
    assert last == check
    error = max(
        float(abs(response(*group.transpose(1, 0, 2))[0] - p).max())
        for series in (settings, alt)
        for group in series.transpose(1, 0, 2, 3)
    )
    p0, q, _ = response(*settings[:, 1].transpose(1, 0, 2))
    qerror = float(np.max(abs(q - response(*alt[:, 1].transpose(1, 0, 2))[1])))
    if max(error, qerror) > PAD:
        raise ArithmeticError("release mismatch")
    tests = {
        name: design(*group.transpose(1, 0, 2))
        for name, group in zip(
            ("opening", "cut", "detector"), settings.transpose(1, 0, 2, 3), strict=True
        )
    }
    positive = np.array([signs[t - 1, j] for _, _, t, j, _, _ in idx])
    np.testing.assert_array_equal(positive, [r["sign"] for r in rows])
    assert (abs(positive) == 1).all()
    picked = positive[:, None] == 1
    full = np.where(picked, p[:, None], 1 - p[:, None])
    other = np.where(picked, q, 1 - q)
    if min(full.min(), other.min()) <= PAD:
        raise ArithmeticError("unresolved likelihood")

    def bound(d):
        return [fsum(map(log, col)) for col in ((full + d) / (other - d)).T]

    low, high = bound(-PAD), bound(PAD)
    comparisons = [
        dict(port=i, low=u, high=v, exceeds=u > LIMIT)
        for i, (u, v) in enumerate(zip(low, high, strict=True))
    ]
    return dict(
        source=sha256(source).hexdigest(),
        active=case["active"],
        n=len(rows),
        plus=int(picked.sum()),
        expected=fsum(p0),
        nominal_error=error,
        port_error=qerror,
        design=tests,
        padding=PAD,
        threshold=LIMIT,
        ports=comparisons,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
