import json
import numpy as np

from . import live_prompt as trial

echo = trial.echo


def test_replay_and_controls():
    data = json.loads(trial.OUT.read_bytes())
    assert data == trial.read()
    assert data["paths"][1] == [291, 290, 481, 483, 480]
    assert data["reciprocal_sums_1e12"] == [613011148243, 532857875204]
    rows = data["comparisons"]
    assert {
        (r["sender"], r["receiver"])
        for r in rows
        if r["launch_zero"][:2] != r["launch_before_contact"][:2]
    } == {(2, 0), (1, 3)}
    assert len({tuple(r["launch_before_contact"][:2]) for r in rows}) == 1
    assert len({r["launch_before_contact"][2] for r in rows}) > 1


def test_propagate_actual_settings():
    states, (a, b) = echo.refs.model()
    for i, j in ((2, 0), (1, 3), (4, 2)):
        rho = states[0]
        order = np.argsort(echo.ROWS[i].ravel())
        ids = echo.ROWS[j].ravel()
        for stage in (0, 1):
            rest = sum(rho[np.ix_(row, row)] for row in echo.ROWS[i])
            answer = np.zeros(3 - stage)
            for setting in echo.v.settings():
                row = np.kron(setting - echo.v.MIXED, rest)[np.ix_(order, order)]
                for n, gate in enumerate((a, b, a)[stage:]):
                    row = gate @ row @ gate.conj().T
                    local = np.trace(
                        row[np.ix_(ids, ids)].reshape(3, 81, 3, 81), axis1=1, axis2=3
                    )
                    answer[n] += np.trace(local @ setting).real / 8
            expected = trial.measure([rho], i, j, stage)[0]
            np.testing.assert_allclose(answer[:-1], 0, atol=1e-13)
            assert abs(answer[-1] - expected) < 1e-13
            rho = a @ rho @ a.conj().T


def test_cone_on_arbitrary_inputs():
    # Commute the receiver's outward visit before the sender's first contact.
    rng = np.random.default_rng(426)
    w = rng.normal(size=243) + 1j * rng.normal(size=243)
    w = w / np.linalg.norm(w)
    rho = np.outer(w, w.conj())
    for i, j in echo.PAIRS:
        p = (i - (i > j)) % 2
        after = w
        for k in (p, p + 2):
            if j in (k, k + 1):
                after = (w + 1j * w[echo.SWAPS[k]]) / np.sqrt(2)
        edge = min(j, (i + j) // 2)
        odd = np.linalg.norm(after - after[echo.SWAPS[edge]]) ** 2 / 4
        got = trial.measure([rho], i, j, p)[0]
        assert abs(got - (1 + 3 * odd) / 8) < 1e-13
