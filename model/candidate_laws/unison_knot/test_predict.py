"""Real Relay delivery as a transport control. The pair tables are forecasts only."""

from math import sqrt

import numpy as np
import pytest

from ..unison_relay import trace
from ..unison_relay.elapsed import circle_runs
from ..unison_reply import front
from . import predict


@pytest.fixture(scope="module")
def arm():
    return next(a for key, a in circle_runs.load() if key == "202612593")


def test_vacancies_to_two_reads(arm):
    info, tape, signs = arm
    words = front._words(info)
    assert "seed" not in info
    assert info["passes"] == 2
    # Track strict repairs separately. Entangling these as well would
    # attach two extra partners to the selected pair.
    tags = list(range(20))
    paths = {6: [6], 15: [15]}
    meetings = []
    for k, lab in enumerate(tape["lab"]):
        for a, b in front._contacts(lab):
            word = int(words[k, a, list(lab[a]).index(b)])
            x, y, u = word // 27, word // 9 % 3, word // 3 % 3
            if x != 1 and y != 1 and ({tags[a], tags[b]} & paths.keys()):
                meetings.append((k + 1, a, b, word, tags[a], tags[b]))
            if u != x:
                tags[a], tags[b] = tags[b], tags[a]
                for site in (a, b):
                    if tags[site] in paths:
                        paths[tags[site]].append(site)
        for tag in paths:
            assert bool(signs[k, tags.index(tag)]) == bool(k)
    assert paths == {6: [6, 16, 11, 12], 15: [15, 5, 1, 2, 3]}
    assert sorted(meetings) == [
        (1, 6, 15, 0, 6, 15),
        (2, 2, 3, 22, 15, 8),
        (2, 11, 12, 22, 6, 9),
    ]
    assert signs[1, [12, 3]].tolist() == [1, -1]


def test_native_and_held_readings(arm):
    info, tape, _ = arm
    # The reader must also work with every detector and closing meter redacted.
    redacted = (info, {k: tape[k] for k in ("lab", "lo", "hi")}, None)
    table = predict.predict(redacted)
    np.testing.assert_allclose(
        table, [[0.05576045, 0.18986058], [0.12766779, 0.62671118]], rtol=0, atol=1e-8
    )
    p, q = trace.probabilities(arm)[1, [12, 3]]
    control = predict.predict(redacted, coupled=False)
    np.testing.assert_allclose(
        control, np.outer([p, 1 - p], [q, 1 - q]), rtol=0, atol=1e-12
    )
    assert abs(np.linalg.det(table)) > 0.01
    with pytest.raises(ValueError, match="contact words"):
        bad = dict(tape, lab=tape["lab"].copy())
        bad["lab"][0, 6, :2] = bad["lab"][0, 6, 1::-1]
        predict.directions((info, bad, None))


def test_basis_phases_and_complement(arm):
    dirs = predict.directions(arm)
    for site, basis in dirs.items():
        np.testing.assert_allclose(
            basis.conj().T @ basis, np.eye(2), atol=1e-12, rtol=0
        )
        for j in (1, 2, 3):
            ray = (basis[:, 0] + 1j**j * basis[:, 1]) / sqrt(2)
            known = trace.probabilities(arm, j, origin={12: 6, 3: 15}[site])[1, site]
            p = abs(np.vdot(predict.native(site), ray)) ** 2
            assert abs(p - known) < 1e-12
    settings = {site: basis[:, 0] for site, basis in dirs.items()}
    np.testing.assert_allclose(
        predict.joint(dirs, settings), np.full((2, 2), 0.25), atol=1e-12
    )
    settings[12] = 2 * settings[12]
    with pytest.raises(ValueError, match="unit"):
        predict.joint(dirs, settings)


def test_joint_analyzer_algebra(arm):
    """Conditional setting predictions, not independently chosen measurements."""
    dirs = predict.directions(arm)
    # Equatorial upper-arm tests. At the other wing take Y and a
    # half-strength Z test whose extra mode lies outside the logical pair.
    a = [dirs[12] @ np.array([1, (1 + j * 2j) / sqrt(5)]) / sqrt(2) for j in (1, -1)]
    d = dirs[3][:, 1]
    orth = np.zeros(5, complex)
    orth[3], orth[4] = -d[4].conjugate(), d[3].conjugate()
    b = [(dirs[3][:, 0] + orth) / sqrt(2), dirs[3] @ np.array([1, 1j]) / sqrt(2)]

    def compare(coupled):
        tables = np.array(
            [
                [predict.joint(dirs, {12: x, 3: y}, coupled=coupled) for y in b]
                for x in a
            ]
        )
        np.testing.assert_allclose(
            tables[0].sum(axis=1), tables[1].sum(axis=1), atol=1e-12
        )
        np.testing.assert_allclose(
            tables[:, 0].sum(axis=2), tables[:, 1].sum(axis=2), atol=1e-12
        )
        corr = np.einsum("xyij,i,j->xy", tables, [1, -1], [1, -1])
        return corr[0].sum() + corr[1, 0] - corr[1, 1]

    assert abs(compare(True) - sqrt(5)) < 1e-12
    assert abs(compare(False)) <= 2
