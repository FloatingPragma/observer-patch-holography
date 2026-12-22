"""Checks of the path convention and the correlated Gaussian projection."""
import base64
from hashlib import sha256
import json
import zlib

import numpy as np
import pytest

from ..chime import sphere
from ..unison import candidate
from . import minority as m


def test_tied_opening_tracks_vacancy_to_annihilation():
    # Construct two full writes on the 20-home contact graph. A vacancy and
    # a double first wait apart. In write two the vacancy moves into a site
    # next to the double and disappears at that site's later appointment.
    faces = sphere.sphere(0).tolist()
    log = dict(faces=faces, neighbors=sphere.adjacency(faces), ballots=list(range(20)))
    visits, order, ind, *_ = candidate.appointments(log)
    log["partners"] = visits
    a, b = order[0]
    c = next(i for i in visits[b] if i != a and i not in visits[a])
    loads = np.ones(len(faces), dtype=np.uint8)
    loads[a], loads[c] = 0, 2
    log["initial_loads"] = loads.tolist()
    codes = []
    for t in range(2):
        coins = np.zeros(len(order), dtype=int)
        tmp = loads.copy()
        for idx, (i, j) in enumerate(order):
            x, y = int(tmp[i]), int(tmp[j])
            coins[idx] = int(x > y)
            if t == 1 and idx == 0:
                coins[idx] = 1
            z = (x+y)//2 + ((x+y)%2)*coins[idx]
            tmp[i], tmp[j] = z, x+y-z
        codes.append(sphere._pass(loads, sphere._layers(order, visits), coins))
    assert np.all(loads == 1)
    raw = np.concatenate(codes, axis=1).tobytes()
    log.update(records=base64.b64encode(zlib.compress(raw)), records_sha256=sha256(raw).hexdigest())
    signs = np.zeros((2, len(faces)), dtype=int)
    signs[1, [a, b, c]] = [-1, 1, -1]
    track, flux, gain, mask = m.path(log, signs)
    assert track["load"] == 0 and track["origin"] == a
    assert track["destinations"] == [[], [b]] and track["terminal_partner"] == c
    assert track["scored_moves"] == track["negative_sign_moves"] == 1
    assert flux[1, ind[0]] == 1 and gain[1, ind[0]] == -1
    terminal = ind[order.index(tuple(sorted((b, c))))]
    assert not mask[1, terminal] and gain[1, terminal] == 1
    signs[1, a] = 0
    with pytest.raises(ValueError, match="receiver sign"):
        m.path(log, signs)


def test_forward_error_columns_and_warm_cancellation():
    # Independent forward simulation of all affine columns. Include both
    # half kick recoils and separate opening and rate errors on each write.
    rng = np.random.default_rng(2718)
    T, q, h, s, pin = 5, 3, 1/3, 1/3, .23
    edges = np.array([[0, 1], [1, 2], [0, 2]])
    G = (np.eye(q)[edges[:, 0]]-np.eye(q)[edges[:, 1]])/np.sqrt([1., .87, 1.2])
    B = np.vstack((G, pin*np.eye(q)))
    b = len(B)
    width = 3*b+2*q
    eye = np.eye(2*q+T*width+1)
    x = eye[:q].copy()
    p = eye[q:2*q].copy()
    d = rng.uniform(.1, .95, (T, q))
    drive = rng.normal(size=(T, q))
    v = rng.normal(size=(T, q))
    v[0] = 0
    nominal = .47
    rates, positions, K = [], [], []
    for t in range(T):
        start = 2*q+t*width
        pos, left, eta, drift, right = np.split(
            eye[start:start+width], np.cumsum([b, b, q, q]))
        spring = B.T @ np.diag(np.r_[d[t, edges].mean(axis=1), np.ones(q)]) @ B
        K.append(spring)
        positions.append(np.linalg.pinv(B) @ (B @ x+pos/np.sqrt(s)))
        p += -h/2*spring @ x + np.sqrt(s/4)*B.T @ left
        p[:, -1] += drive[t]+(nominal-1)*v[t]
        rates.append(p+eta/np.sqrt(2*s))
        x += h*d[t, :, None]*p + np.sqrt(s/2)*drift
        p += -h/2*spring @ x + np.sqrt(s/4)*B.T @ right
    coef = np.zeros(len(eye))
    for t in range(1, T):
        measured = rates[t]-rates[t-1]+h/2*(K[t]+K[t-1]) @ positions[t]
        measured[:, -1] -= drive[t]-v[t]
        coef += v[t] @ measured
    np.testing.assert_allclose(coef[:2*q], 0., atol=1e-13)
    C = np.linalg.inv(B.T @ B)/s
    sample = rng.normal(size=len(coef))
    sample[:2*q] *= 100.
    sample[-1] = 1.
    stats = m.projection(G, pin**2, edges, d, np.stack(rates) @ sample,
                         np.stack(positions) @ sample, C, drive, v)
    np.testing.assert_allclose(stats["I"]*nominal, coef[-1], atol=1e-12)
    np.testing.assert_allclose(stats["S"], coef @ sample, atol=1e-12)
    np.testing.assert_allclose(stats["V"], np.sum(coef[2*q:-1]**2), atol=1e-12)
    assert m.estimate([dict(I=0, S=0, V=0, background=0)])["gain"] is None


def test_tide_path_and_report():
    root = m.HERE.parent/"unison_tide"
    ref = json.loads((root/"manifest.json").read_bytes())
    folder = root/"records"/"L1-2502"
    trial = m.trial(folder, "tide", ref[folder.name])
    track = trial["track"]
    assert track["first_write"] == 11 and track["unique_writes"] == 25
    assert track["moves"] == 42 and track["load"] == 0
    assert sum(map(len, track["destinations"])) == 42
    with pytest.raises(ValueError, match="instrument mismatch"):
        m.trial(folder, "weave", ref[folder.name])


def test_weave_assignment_from_receiving_endpoint():
    from ..chime import memory
    folder = m.HERE / "records" / "L1-7302"
    info, tape, hands, _ = m.read.receive(folder)
    assert "lab" not in tape
    track, flux, gain, moves = m.path(info, hands)
    n, T = len(info["faces"]), len(hands)
    slots = memory.chart(info)[2]
    words = sphere._codes(info).reshape(n, T, 3).astype(int)
    # Rebuild from just the local record in which a load increases.
    copy = np.zeros_like(flux)
    for i, t, s in zip(*np.nonzero(words//3 % 3 > words//27)):
        j = info["partners"][i][s]
        col = slots[i, info["neighbors"][i].index(j)]
        assert hands[t, i] != 0
        copy[t, col] = (1 if i < j else -1)*hands[t, i]
    np.testing.assert_array_equal(copy, flux*gain)
    assert np.count_nonzero(copy) > 0
    assert int(moves.sum()) == track["moves"]
