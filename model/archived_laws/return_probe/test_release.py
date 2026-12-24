"""Check transitivity and both arms of the complete public release."""

from itertools import product

from ..return_vote import law, run
from ..return_vote.frames import R, ports, turns
from . import hardware, panel, release


def test_every_alignment():
    signs = list(product(ports, (1, -1)))
    for (i, s), (j, t) in product(signs, repeat=2):
        g = release.alignment(i, j)
        assert g in turns and g[i] == j

        def f(q, r):
            return g[q], s * t * r

        assert f(i, s) == (j, t)
        assert {f(*x) for x in signs} == set(signs)
        for k in ports:
            ring = tuple(g[x] for x in R[k])
            target = R[g[k]]
            assert any(ring == target[b:] + target[:b] for b in range(5))


def test_shared_answer_without_the_old_context():
    mesh, desk = law.issue(next(run.screens()))
    public, witness = [
        law.read(panel.settled(mesh, desk, 23124004, a)[1][3]) for a in release.ARMS
    ]
    assert set(public) == set(witness) == set(desk)
    assert public != witness
    assert all(public[k] == witness[k] for _, _, k, _ in hardware.layout(desk).values())
