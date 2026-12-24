"""Check sign-only interventions with no scalar output on either preparation."""

from random import Random

from flint import ctx

from ..return_vote.frames import ports
from . import binary, biased


def test_binary_answers_and_projection_comparison():
    with ctx.workprec(128):
        for i in ports:
            for j in ports:
                for swap in (True, False):
                    seed = f"fresh/{i}/{j}/{swap}"
                    a, b = (i, 1), (j, -1)
                    x = binary.ask(Random(seed), binary.port(a), binary.port(b), swap)
                    y = biased.channel(
                        Random(seed),
                        lambda r: biased.dot(biased.vector(a), r),
                        lambda r: biased.dot(biased.vector(b), r),
                        swap,
                    )
                    assert x == y


def test_outcome_survives_delivery():
    from . import panel
    from ..return_vote import law, run

    mesh, desk = law.issue(next(run.screens()))
    for arm in panel.TRANSVERSE[1:]:
        assert panel.settled(mesh, desk, 23124002, arm) == panel.settled(
            mesh, desk, 23124002, arm, alternative=binary.Binary
        )
