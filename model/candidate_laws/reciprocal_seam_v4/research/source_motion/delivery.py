"""Ordinary positive-arm records and what goes wrong if the converter stays live."""

import numpy as np
from scipy.linalg import expm

from ..native_pairs import cable
from . import physical


def audit():
    rows = []
    for t in (1, 2):
        for net in (0, 1):
            words, ranks, _ = physical.basis(2, net)
            launch = ranks[net]
            ideal = np.zeros(len(words), complex)
            if net:
                ideal[ranks[[1, 2]]] = cable.arm().evolve(t)
            else:
                ideal[launch] = 1.
            settings = [physical.operator(0, 2, net, enabled=on).toarray()
                        for on in (False, True)]
            idle, active = [expm(-1j*t*h)[:, launch] for h in settings]
            other = [int(w).bit_count() != net for w in words]
            rows.append(dict(net=net, count=t, isolation=float(np.linalg.norm(idle-ideal)),
                             ordinary=float(abs(ideal[ranks[2*net]])**2),
                             armed=float(abs(active[ranks[2*net]])**2),
                             extra=float(np.linalg.norm(active[other])**2)))
    return rows
