import itertools

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_02.common_receiver import __main__ as meter


def test_native_branch_against_full_endpoint_kraus():
    rng = np.random.default_rng(18)
    states = []
    for _ in range(2):
        m = rng.normal(size=(3, 3)) + 1j*rng.normal(size=(3, 3))
        rho = m @ m.conj().T
        states.append(rho / np.trace(rho))
    a, d = states
    embedded = [np.kron(np.diag([0, 1]), rho) for rho in states]
    start = np.kron(*embedded)
    swap = np.eye(36).reshape(6,6,36).swapaxes(0,1).reshape(36,36)
    tested = meter.contacts(a, d, (0, 1), 1, "native")
    for aa, bb, ab in itertools.product((0,1), repeat=3):
        idx = 4*aa + 2*bb + ab
        weight = np.prod([(1 + (2*bit-1)*np.trace(state@state).real)/2
                          for bit, state in zip((aa,bb),states,strict=True)])
        proj = (np.eye(36)+(2*ab-1)*swap)/2
        active = aa+bb-2*ab>0
        out = law.channel(law.pair_kraus(law.seam_kraus((0,1),np.sqrt(2) if active else 0)),
                          proj @ start @ proj)
        actual = law.marginals(out)[1][3:,3:] * weight
        np.testing.assert_allclose(tested[idx], actual, atol=2e-13)
    np.testing.assert_allclose(sum(x.trace() for x in tested), 1., atol=1e-12)


def test_common_store_capacity_and_parked_addition():
    cold, one, two = [np.diag(row) for row in np.eye(3)]
    path = meter.path_for(4)
    p = meter.joint_table([one,two],cold,np.eye(3),path,1,"parked_turn").sum(axis=(0,1))
    np.testing.assert_allclose(p,[.25,.25,.5],atol=2e-11)
    assert path[0] != path[2]
    assert tuple(sorted((path[0],path[2]))) not in law.LABELLING

def test_three_register_joint_history_and_parked_standards():
    from model.candidate_laws.mamenas_visser.openwave.row_02.common_receiver import capacity
    basis = np.eye(3)
    psi = np.array([1, 1j, -1]) / np.sqrt(3)
    first = meter.outer(psi)
    cold = meter.outer(basis[:, 0])
    second = meter.outer(basis[:, 1])
    path = meter.path_for(4)
    for arm in ("native", "parked_turn"):
        full = capacity.response([first, second], basis, path, 1, arm)
        marginal = full.sum(axis=(2, 4))
        reduced = meter.joint_table([first, second], cold, basis, path, 1, arm)
        np.testing.assert_allclose(marginal, reduced, atol=5e-12)
    total = np.indices((3, 3, 3)).sum(axis=0)
    for a, b in itertools.product(range(3), repeat=2):
        pair = [meter.outer(basis[:, j]) for j in (a, b)]
        triple = capacity.response(pair, basis, path, 1, "parked_turn").sum(axis=(0, 1))
        assert triple[total != a + b].sum() < 1e-11
