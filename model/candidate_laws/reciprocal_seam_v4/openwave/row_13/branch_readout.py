"""Keep, separate or copy the two neutral fragments after one successful breakup."""

from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from . import escape as e

SCALE = 10**10
WEIGHT = 10**4
MODES = ("left", "right", "copied")


def patterns():
    return ("CCLCU", "CLCCU", "UCCLC", "UCLCC")


def coordinates(mode):
    if mode == "copied":
        return np.array([np.diag(x) for x in np.eye(16)])
    v = np.eye(4)
    hs = [np.diag(x) for x in v]
    for j, k in combinations(range(4), 2):
        for phase in (1, 1j):
            z = phase * np.outer(v[j], v[k])
            hs.append(z + z.conj().T)
    return np.array(hs)


def lift(mode, h):
    if mode == "copied":
        return h
    return np.kron(h, np.eye(4)) if mode == "left" else np.kron(np.eye(4), h)


def halves(x):
    return (x[:, :3], x[:, 3:])


def design(mode, x):
    from scipy.optimize import linprog

    # Impose the four semidefinite inequalities on finitely many trial directions.
    v, w = (np.linalg.qr(r)[0] for r in halves(x))
    h = coordinates(mode)
    full = np.array([lift(mode, z) for z in h])
    blocks = [h, -h, -v.conj().T @ full @ v, w.conj().T @ full @ w]
    rows, rhs, hidden = [], [], []
    best = -1
    weights = np.zeros(16)
    t = 0.0
    for step in range(160):
        for j, block in enumerate(blocks):
            vals, vecs = np.linalg.eigh(np.einsum("k,kij->ij", weights, block))
            for column in range(len(vals)):
                if step and vals[column] < (1 if j < 2 else -t) - 1e-6:
                    continue
                u = vecs[:, column]
                rows.append(np.r_[((u.conj() @ block) @ u).real, int(j >= 2)])
                rhs.append(int(j < 2))
                hidden.append((j, u))
        solution = linprog(
            np.r_[np.zeros(16), -1], np.array(rows), np.array(rhs), bounds=(-1, 1)
        )
        assert solution.success
        t = solution.x[-1]
        weights = solution.x[:-1]
        norm = max(1, np.linalg.norm(np.einsum("k,kij->ij", weights, h), 2))
        trial = np.rint(weights * (WEIGHT - 5) / norm).astype(int)
        first = np.einsum("k,kij->ij", trial, full) / WEIGHT
        score = min(
            np.linalg.eigvalsh(k)[0]
            for k in (v.conj().T @ first @ v, -w.conj().T @ first @ w)
        )
        if score > best:
            out, best = trial, score
        if t - best < 0.0002:
            break
    noise = []
    for j, arm in enumerate(halves(x), 2):
        rho = sum(
            -weight * np.outer(dirn, dirn.conj())
            for (index, dirn), weight in zip(
                hidden, solution.ineqlin.marginals, strict=True
            )
            if index == j
        )
        val, u = np.linalg.eigh(rho)
        factor = (u * np.sqrt(np.maximum(0, val))) @ u.conj().T
        noise.append(np.linalg.solve(np.linalg.qr(arm)[1], factor))
    return out.tolist(), np.array(noise)


MIX = 1000
CAP = 10**7


def integers(a):
    return dict(
        real=np.rint(a.real).astype(int).tolist(),
        imag=np.rint(a.imag).astype(int).tolist(),
    )


def reduce(mode, y):
    if mode == "copied":
        return np.diag(np.diag(y))
    i = 1 if mode == "left" else 0
    return np.trace(y.reshape(4, 4, 4, 4), axis1=i, axis2=i + 2)


def alternative(mode, x, witness=None):
    if witness is None:
        coefficients, mixtures = design(mode, x)
        witness = dict(
            coefficients=coefficients, mixtures=[integers(z * MIX) for z in mixtures]
        )
    h = np.einsum("k,kij->ij", witness["coefficients"], coordinates(mode)) / WEIGHT
    joint = lift(mode, h)
    assert np.linalg.norm(h, 2) < 1
    bounds = []
    hard = []
    for j, arm in enumerate(halves(x)):
        v = np.linalg.qr(arm)[0]
        bounds.append(
            float((1 + np.linalg.eigvalsh((-1) ** j * v.conj().T @ joint @ v)[0]) / 2)
        )
        outputs = arm @ e.decode(witness["mixtures"][j]) / MIX
        hard.append(reduce(mode, outputs @ outputs.conj().T))
    delta = (hard[0] - hard[1]) / sum(hard).trace().real
    vals, u = np.linalg.eigh(delta)
    top = (1 + np.abs(vals).sum()) / 2
    if mode != "copied":
        witness["cap"] = integers((u * abs(vals)) @ u.conj().T * CAP + 6 * np.eye(4))
    return dict(witness=witness, guaranteed=min(bounds), adverse_ceiling=float(top))


def joint(x):
    a, b = halves(x)
    v, w = [np.linalg.qr(z)[0] for z in (a, b)]
    c = float(np.linalg.norm(v.conj().T @ w, 2))
    return dict(
        pass_per_million=[
            (np.linalg.eigvalsh(z.conj().T @ z) * 1e6)[[0, -1]].tolist() for z in (a, b)
        ],
        overlap=c,
        correct=(1 + np.sqrt(1 - c * c).item()) / 2,
        conclusive=1 - c,
        conclusive_per_million=float(np.linalg.eigvalsh(x.conj().T @ x)[0] * 1e6),
    )


def one_way(x):
    # The first reader reports the row. The other retains four coherent choices.
    rows = x.reshape(4, 4, 6)
    cases = [rows[:, :, :3], rows[:, :, 3:]]
    null = [np.linalg.svd(v)[0][:, :, -1] for v in cases]
    output = {}
    for j, arm in enumerate(cases):
        amplitudes = np.einsum("ij,ijk->ik", null[1 - j].conj(), arm)
        hit = amplitudes.conj().T @ amplitudes / 2
        inv = np.linalg.inv(np.linalg.qr(arm.reshape(16, 3))[1])
        output["NP"[j]] = dict(
            per_million=float(np.linalg.eigvalsh(hit)[0] * 1e6),
            conditional=float(np.linalg.eigvalsh(inv.conj().T @ hit @ inv)[0]),
        )
    return output


def read(mounted=False, redesign=False):
    path = Path(__file__).with_suffix(".json")
    saved = (
        {}
        if redesign or not path.exists()
        else json.loads(path.read_bytes())["alternatives"]
    )
    raw = Path(e.__file__).with_suffix(".json").read_bytes()
    data = json.loads(raw)
    assert data["manifest"] == e.m.source(mounted)[0]["manifest_sha256"]
    assert all(data[k] == z for k, z in e.m.route(12, mounted).items())
    source = next(row for row in data["release"] if row["count"] == 20)
    full = e.decode(source["fragment_block"])
    pin = integers(full * SCALE)
    x = e.decode(pin) / SCALE
    assert x.shape == (16, 6) and abs(x - full).max() < 1 / SCALE
    cases = {
        mode: alternative(mode, x, saved.get(mode, {}).get("witness")) for mode in MODES
    }
    return dict(
        manifest=data["manifest"],
        input_sha256=sha256(raw).hexdigest(),
        count=20,
        patterns=list(patterns()),
        amplitude_scale=SCALE,
        amplitudes=pin,
        detector_scale=WEIGHT,
        mixture_scale=MIX,
        cap_scale=CAP,
        joint=joint(x),
        one_way=one_way(x),
        alternatives=cases,
    )


if __name__ == "__main__":
    e.cli(read, __file__)
