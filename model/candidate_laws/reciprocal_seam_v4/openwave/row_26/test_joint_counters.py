"""Independent count propagation and timing control for the joint protocol."""

from fractions import Fraction
import json

import numpy as np

from . import joint_counters as j


def test_full_and_pooled_ranks():
    report = j.report()
    assert json.loads(j.OUT.read_text()) == json.loads(json.dumps(report, default=str))
    assert [x[-1] for x in report["raw"].values()] == [7, 16, 34, 41, 41]
    panels = list(report["signed"].values())
    assert [x["joint"][1:] for x in panels] == [(3, 6), (4, 22), (4, 41)]
    assert [x["separate"][1:] for x in panels] == [(0, 2), (4, 8), (4, 14)]
    assert panels[1]["extra_net_loss"] == [Fraction(-1, 40320), Fraction(-19, 13440)]
    assert Fraction(report["worst_drive_error_gain"]) < 4000
    # Totals change only on DG and BC. Moving each terminal question up
    # until just after the last boundary turn must give the same response.
    for early, late in [((3,), (5,)), ((3, 8), (5, 10))]:
        actual = j.flux((0, 1), early)
        expected = j.flux((0, 1), late)
        assert actual.keys() == expected.keys()
        for key in actual:
            np.testing.assert_array_equal(actual[key], expected[key])


def test_terminal_occupations_and_invasive_joint_counts():
    cols, _, rows = j.launch()
    frame = np.linalg.qr(cols)[0].astype(complex)

    def step(a):
        for idx in rows:
            a = (a + 1j * a[idx]) / (1 + 1j)
        return a

    f = frame.conj().T @ step(frame)
    # Independently replay the two counts on all 42 orthogonal inputs.
    # Include real and imaginary source directions to check contraction signs.
    targets = j.records((0, 1), (6,))[0]
    first = rows[0]
    for initial, mask in j.blocks((0, 1)).items():
        a = step(mask[:, None] * frame)
        a = (a + 1j * a[first]) / (1 + 1j)
        for final, end in j.blocks((0, 1)).items():
            effect = a[end].conj().T @ a[end]
            m = np.trace(effect)
            q = np.trace(f @ effect)
            measured = [m / 42, (q.real - f.trace().real * m / 42) / 42, q.imag / 42]
            target = targets.get((initial, final), np.zeros(4))
            np.testing.assert_allclose(
                measured, np.array(target[1:4], float), atol=2e-14, rtol=0
            )
    # Uniform singlet input. Compare absence vs presence of the other mark,
    # retaining subnormalization of every first answer.
    for i in range(2):
        single = j.flux((i,), (10,))
        joint = j.flux((0, 1), (10,))
        changes = []
        for k in range(-2, 3):
            expected = single[((k,),)][1]
            observed = sum(row[1] for (word,), row in joint.items() if word[i] == k)
            changes.append(observed - expected)
        assert sum(changes) == 0 and any(changes)
        # No such difference at the first return.
        later = j.flux((0, 1), (5,))
        for (word,), r in j.flux((i,), (5,)).items():
            np.testing.assert_array_equal(
                r, sum(v for (w,), v in later.items() if w[i] == word[0])
            )
