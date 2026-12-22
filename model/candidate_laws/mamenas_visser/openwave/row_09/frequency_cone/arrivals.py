"""Independent post-flight acquisitions on the actual unnormalized emitted specimen."""
import math
import random

import numpy as np

from .experiment import code, counts, emitted, evolve, losses, modes, route


def one(rng, guide, b, level, transport):
    n = len(guide["cells"])
    rails, coin = code(b)
    rho = rails.conj().T @ emitted(b, level)[1] @ rails
    eig, basis = np.linalg.eigh(rho)
    herald = float(np.trace(rho).real)
    w = (1-2**-20)**guide["primitives"]
    joint, position = np.zeros(2*n), np.zeros(n)
    for weight, spin in zip(eig, basis.T, strict=True):
        if weight < 1e-13:
            continue
        launch = np.zeros((n,2), dtype=complex)
        launch[0] = spin
        material = evolve(launch, coin, guide, transport=transport)
        position += w * weight * np.sum(abs(material)**2, axis=1)
        for i in range(n):
            q = math.tau*i/n
            ramp = np.exp(1j*q*np.arange(n))/math.sqrt(n)
            at_bin = ramp.conj() @ material
            for s, axis in enumerate(modes(coin,q)):
                joint[2*i+s] += w*weight*abs(np.vdot(axis, at_bin))**2
    failure, _, _ = losses(w, 1, 0, herald)
    if abs(position.sum()-joint.sum()) > 1e-12:
        raise ValueError("receivers disagree on total delivered material")
    return {name: counts(rng, [*p, *failure, 1-herald]) for name, p in
            (("winding_sign", joint), ("owner", position))}


def acquire_arrivals(seed):
    rng = random.Random(seed)
    boards = []
    for level in range(3):
        guide = route(level)
        rows = [{name: {arm: one(rng, guide, b, source_level, moving) for arm, moving in
                        (("active", True), ("parked", False))} for name, source_level in
                 (("upper", 2), ("lower", 0))} for b in (0,1)]
        boards.append({"n": len(guide["cells"]), "sectors": rows})
    return {"seed": seed, "boards": boards}
