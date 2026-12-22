"""Checks with explicit tensor SWAPs and an independently written count reader."""
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from . import headline

HERE = Path(__file__).parent


def test_independent_count_reduction():
    assert len(headline.check()) == 2


def test_full_register_instrument_and_compression():
    # No producer import. Represent both native six-level operands and a truly
    # separate idle reference. Enforce the quantum instrument before reducing.
    swap = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    pos, neg = (np.eye(36) + swap) / 2, (np.eye(36) - swap) / 2
    for p, m in ((pos, neg), (pos + 0.5j * neg, (3**0.5/2) * neg)):
        assert np.allclose(p.conj().T @ p + m.conj().T @ m, np.eye(36))
        assert np.allclose(p @ swap, swap @ p)
    ring = json.loads((HERE / "records.json").read_text())["native_port_cycle"]
    test = np.zeros((6, 6, 3), complex)
    test[0, 0, 0] = 0.5j
    test[0, 1, 1] = 1 / 2
    test[1, 0, 1] = 1j / 2
    test[0, 1, 2] = 1 / 2
    applied = pos @ test.reshape(36, 3)
    for a, b in zip(ring, ring[1:] + ring[:1], strict=True):
        assert tuple(sorted((a, b))) in law.LABELLING
        ops = law.pair_kraus(law.seam_kraus((a, b), 0))
        assert np.allclose(ops[0] @ applied, applied)
        assert all(np.allclose(k @ applied, 0) for k in ops[1:])
    assert np.allclose(applied.reshape(6, 6, 3), (test + test.swapaxes(0, 1)) / 2)


def test_held_waveforms_from_literal_twelve_site_tensors():
    data = json.loads((HERE / "records.json").read_text())
    ring = data["native_port_cycle"]
    n_sites = len(ring)
    # States in this exact invariant subspace use the two enrolled native
    # levels at each physical port. Keep the full tensor, including 0 or
    # multiple marked registers, when applying each physical SWAP.
    shape = (2,) * n_sites
    dimers = np.zeros((6, *shape))
    for j, site in enumerate(ring):
        idx = [0] * n_sites
        idx[site] = 1
        dimers[(j // 2, *idx)] = 2**-0.5
    incidence = [(ring[a], ring[(a+1) % n_sites])
                 for parity in (1, 0) for a in range(parity, n_sites, 2)]
    for m in range(-2, 4):
        weights = np.exp(2j * np.pi * m * np.arange(6) / 6) / np.sqrt(6)
        launch = np.einsum("j,j...->...", weights, dimers)
        for arm, antisymmetric in (("sharp", 0), ("unsharp", 0.5j)):
            state = launch.copy()
            failures = []
            for step in range(1, 5):
                for a, b in incidence:
                    exchanged = state.swapaxes(a, b)
                    old = np.vdot(state, state).real
                    state = (state + exchanged + antisymmetric * (state - exchanged)) / 2
                    failures.append((old - np.vdot(state, state).real) / 2)
                if step not in (1, 2, 4):
                    continue
                t = np.vdot(launch, state)
                leftover = (np.vdot(state, state).real - abs(t)**2) / 2
                for axis, u in (("X", 1), ("Y", -1j)):
                    weights = [abs(1 + u*t)**2/4, abs(1 - u*t)**2/4, leftover, *failures]
                    assert abs(sum(weights)-1) < 1e-12
                    for lab in data["labs"]:
                        bank = lab["modes"][str(m)]["temporal"][arm][str(step)][axis]
                        measured = np.array(bank["counts"]) / data["shots_per_setting"]
                        assert np.max(abs(measured - weights)) < 0.00483
