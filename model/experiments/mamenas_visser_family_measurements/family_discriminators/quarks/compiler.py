"""Compile a projective Weyl pair on the five actual seams incident to one port."""

import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_family_measurements.gauge_symmetry.__main__ import (
    current,
)

HERE = Path(__file__).resolve().parent
IDENTITY = np.eye(3, dtype=complex)
OMEGA = np.exp(2j * np.pi / 3)
CLOCK = np.diag([1, OMEGA, OMEGA**2])
SHIFT = np.roll(IDENTITY, 1, axis=0)
LIMIT = np.sqrt(2.0)


def terms(port, setting, sector):
    if setting == "registered":
        gen = law.generators(*law.port_vectors())
    else:
        gen = current("full")
        if setting == "conjugate":
            gen = law.generators(*law.port_vectors(), charges=-gen[:, :3, :3].imag)
    edges = [e for e in law.LABELLING if port in e]
    block = slice(3 * sector, 3 * sector + 3)
    gamma, delta = zip(
        *(law.seam_terms(gen[a][block, block], gen[b][block, block]) for a, b in edges),
        strict=True,
    )
    return (
        list(edges),
        1j * law.THETA * np.asarray(gamma),
        law.THETA * np.asarray(delta),
    )


def components(x, linear, quadratic, derivative=False):
    s = np.asarray(x)[:, None, None]
    which = np.arange(len(x)) % len(linear)
    first, second = linear[which], quadratic[which]
    h = first * s + second * s**2
    vals, frame = np.linalg.eigh(h)
    adj = frame.conj().swapaxes(1, 2)
    ops = (frame * np.exp(1j * vals)[:, None, :]) @ adj
    if not derivative:
        return ops
    hi, hj = vals[:, :, None], vals[:, None, :]
    kernel = 1j * np.exp(0.5j * (hi + hj)) * np.sinc((hi - hj) / (2 * np.pi))
    tangent = adj @ (first + 2 * s * second) @ frame
    return ops, frame @ (kernel * tangent) @ adj


def evaluate(x, linear, quadratic):
    value = IDENTITY.copy()
    for gate in components(x, linear, quadratic):
        value = gate @ value
    return value


def objective(x, target, linear, quadratic):
    ops, dop = components(x, linear, quadratic, derivative=True)
    prefix = np.empty((len(x) + 1, 3, 3), complex)
    prefix[0] = IDENTITY
    for k, op in enumerate(ops):
        prefix[k + 1] = op @ prefix[k]
    amp = np.vdot(target, prefix[-1]) / 3
    left = target.conj().T
    derivatives = np.empty(len(x), complex)
    for k in range(len(x) - 1, -1, -1):
        derivatives[k] = np.trace(left @ dop[k] @ prefix[k]) / 3
        left = left @ ops[k]
    return float(1 - abs(amp) ** 2), -2 * np.real(amp.conjugate() * derivatives)


def projective_error(goal, op):
    phase = np.vdot(goal, op)
    return float(np.linalg.norm(op - goal * phase / abs(phase)))


def compile_plates(port):
    edges, linear, quad = terms(port, "quadrupole", 0)
    rng = np.random.default_rng(80171)
    for cycles in (16, 32):
        plates = {}
        for name, target in (("A", CLOCK), ("B", SHIFT)):
            initial = rng.uniform(0.08, LIMIT - 0.08, cycles * len(edges))
            res = minimize(
                objective,
                initial,
                args=(target, linear, quad),
                jac=True,
                bounds=[(0, LIMIT)] * len(initial),
                method="L-BFGS-B",
                options={"ftol": 1e-15, "gtol": 1e-11, "maxiter": 650, "maxls": 40},
            )
            x = res.x.round(10).clip(0, LIMIT)
            plates[name] = {
                "contrasts": x.tolist(),
                "projective_frobenius_error": projective_error(
                    target, evaluate(x, linear, quad)
                ),
                "iterations": int(res.nit),
            }
        if (
            max(p["projective_frobenius_error"] for p in plates.values()) < 0.00002
            or cycles == 32
        ):
            return {"port": port, "edges": edges, "cycles": cycles, "plates": plates}


if __name__ == "__main__":
    from model.experiments.mamenas_visser_family_measurements.nucleons import sphere

    cell = json.loads(sphere.EXCERPT.read_bytes())
    port = sphere.first_word(cell).index(0)
    product = compile_plates(port)
    (HERE / "pulses.json").write_text(json.dumps(product, indent=1) + "\n")
    print(
        [(key, p["projective_frobenius_error"]) for key, p in product["plates"].items()]
    )
