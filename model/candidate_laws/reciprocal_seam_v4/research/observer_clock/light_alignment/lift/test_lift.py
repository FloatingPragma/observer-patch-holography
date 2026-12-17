"""Check the closed comparison with complex exchanges and independent pulse trains."""

from dataclasses import replace
from math import pi

import numpy as np
import pytest
from scipy.linalg import block_diag, expm

from ..joint_price import turns
from . import paths, pilot, turn

SIGMA = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])


@pytest.fixture(scope="module")
def prepared():
    return paths.prepare()


def controls(book, rng):
    frames, links = {}, {}
    for pair in book.vectors:
        for i in pair:
            if i not in frames:
                frames[i], _ = np.linalg.qr(rng.normal(size=(2, 2))+1j*rng.normal(size=(2, 2)))
    for (i, j), raw in book.vectors.items():
        if j < i:
            continue
        v = np.array(raw, float)
        v /= np.linalg.norm(v)
        mat = -1j*np.einsum("a,aij->ij", v, SIGMA)
        rotated = np.array([[np.trace(x @ mat @ y @ mat.conj().T)/2 for y in SIGMA]
                            for x in SIGMA])
        np.testing.assert_allclose(rotated, turn.rotate(book.vectors, [(i, j)]), atol=1e-14)
        # Arbitrary site frames and reciprocal link phases.
        transport = frames[j] @ mat @ frames[i].conj().T * np.exp(2j*pi*rng.random())
        _, swap, _ = turns.doublet(transport)
        pulse = expm(-.5j*pi*(np.eye(4)-swap))
        links[i, j] = pulse[2:, :2]
        links[j, i] = pulse[:2, 2:]
    return links, frames


def circuit(links, path):
    op = np.eye(2)
    for step in path:
        op = links[step] @ op
    return op


def comm(a, b):
    return b.conj().T @ a.conj().T @ b @ a


def test_exchange_and_entire_unmarked_contact(prepared):
    book, _ = prepared
    links, frames = controls(book, np.random.default_rng(12071197))
    stored = {(i, j): frames[j] @ frames[i].conj().T for i, j in links}
    for cancel in (False, True):
        table = turn.experiment(book, cancel)
        copies = table["copies"]
        assert copies == (11 if cancel else 21)
        for home, routes, bank in zip(book.tips, book.routes, table["banks"], strict=True):
            ends = []
            for pair, row in zip(routes, bank["ends"], strict=True):
                a, b = [circuit(links, route) for route in pair]
                if cancel:
                    a, b = comm(a, b), a
                closed = np.linalg.matrix_power(comm(a, b), copies)
                ends.append(closed)
                assert abs((1-np.trace(closed)/2)/2 - (1-turn.repeat(row["single"], copies))/2) < 1e-11
                assert row["half"][0] > .8 and row["vector"][1] < .41
                assert row["peak"] <= 29 and row["ceiling"] < 6
                for route in pair:
                    np.testing.assert_allclose(circuit(stored, route), np.eye(2), atol=1e-13)
            _, swap, _ = turns.doublet(links[home])
            gate = block_diag(*ends)
            np.testing.assert_allclose(gate @ swap, swap @ gate, atol=1e-11)
            # Check every input, including a reference entangled with the label.
            op = (np.eye(4)-gate)/2
            target = (1-turn.repeat(bank["ends"][0]["single"], copies))/2
            np.testing.assert_allclose(op.conj().T @ op, target*np.eye(4), atol=1e-11)


def test_two_pulse_banks_without_link_orientations(prepared):
    book, fixture = prepared
    predictions = [pilot.predict(book, v) for v in pilot.tables(book, fixture)]
    assert len(predictions) == 2
    for i, nested in enumerate([False, True]):
        trial = turn.experiment(book, nested)
        for j, bank in enumerate(trial["banks"]):
            centre = bank["ends"][0]["single"]
            for prediction in predictions:
                row = prediction[i][j]
                assert row["copies"] == trial["copies"] and row["own"] == bank["own"]
                assert abs(centre-row["single"]) < 1e-7
                for key, result in (("transfer", bank["ends"][0]), ("local", bank["local"])):
                    lo, hi = result["half"]
                    assert lo <= row[key] <= hi
            if nested and j:
                assert .81 < bank["ends"][0]["half"][0] < bank["ends"][0]["half"][1] < .82
                assert bank["own"] == 15 and bank["local"]["half"][0] > .996
                assert max(row["peak"] for row in bank["ends"]) == 29


def test_forged_records_and_central_phase(prepared):
    book, _ = prepared
    a, b = book.routes[0][0]
    with pytest.raises(ValueError):
        paths.track(a, b[1:])
    damaged = dict(book.vectors)
    damaged[a[0]] = (1, 0, 0)
    with pytest.raises(ValueError):
        turn.record(replace(book, vectors=damaged), (a, b), 1)
    # A clock and shift have a nontrivial central commutator. It can fake a dark
    # port for the simple comparison, including the 21-fold repetition.
    x, _, z = SIGMA
    central = comm(x, z)
    np.testing.assert_array_equal(np.linalg.matrix_power(central, 21), -np.eye(2))
    np.testing.assert_array_equal(comm(central, x), np.eye(2))
