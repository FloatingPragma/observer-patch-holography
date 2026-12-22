"""Verify the single-delivery transfer controls from the opposite endpoints."""

import json
from hashlib import sha256
from math import sqrt

import numpy as np
import pytest
from scipy.special import gammainc, gammaincc, ndtr

from model.candidate_laws.chime import ports, sphere
from model.candidate_laws.unison_loom import connection, reader as field
from model.candidate_laws.unison_thread import window
from model.candidate_laws.unison_thread.reading_check import check_readings
from model.candidate_laws.unison_thread.seat_wave import mix
from model.candidate_laws.unison_thread.seat_wave import settle as s
from model.candidate_laws.unison_weave.law import setup

pytestmark = pytest.mark.usefixtures("archive_arithmetic")

KEYS = ("1952001", "1952002", "1952003")
ALPHA = 0.01 / 12


@pytest.fixture(scope="module")
def packets():
    manifest = json.loads(s.JOINT.read_bytes())
    cases = manifest.pop("cases")
    assert manifest == s.mix_pin() and tuple(cases) == KEYS
    assert (
        manifest["mixture"] == sha256((s.HERE / "MIX_PLAN.md").read_bytes()).hexdigest()
    )
    data = {}
    # verified() checks the full digest, all commitments, both receivers'
    # comparison records, hand answers and seals on each complete replay.
    for k, h, t in s.verified(s.JOINT, s.MIX, s.mix_pin()):
        row = cases[k]
        a, b = row["seals"]
        assert "seed" not in h
        assert a["active_sha256"] == b["active_sha256"]
        assert h["strict_repairs"] == row["strict"]
        assert h["passes"] == row["writes"] == len(t["rate"])
        assert h["stop_flags"][:-1] == [3] * h["passes"] and h["stop_flags"][-1] != 3
        for rec, node, lag in ((a, 0, 23), (b, 319, 21)):
            assert rec["receiver"] == node and rec["first"] == 0
            assert rec["last_repair"] == row["writes"]
            assert rec["seal"] - 1 == rec["last_receipt"] == row["writes"] + lag
        data[k] = (h, t)
    assert [h["passes"] for h, _ in data.values()] == [1289, 133, 186]
    return data


def signed(h, t, ends, n):
    # Read the higher-address word, reversing its own gain. A current
    # on incoming total 2 can only be a cancellation.
    low, high = ends.T
    code = sphere._codes(h).reshape(320, -1, 3).transpose(1, 0, 2)[:n]
    visits = t["lab"][:n, high] == low[None, :, None]
    assert np.all(visits.sum(-1) == 1)
    w = (code[:, high] * visits).sum(-1).astype(int)
    a, b, x, y = (w // k % 3 for k in (27, 9, 3, 1))
    gain = a - x
    assert np.array_equal(gain, y - b)
    total = a + b
    assert np.all((gain == 0) | ((total == 2) & (a != b)) | (total % 2 == 1))
    return {k: np.where(total == d, gain, 0) for k, d in (("C", 2), ("D", 3), ("V", 1))}


def native(mesh, h, opening, gain, tangent=False):
    # Native gradient and block exponential with only the initial offer
    # differences and measured prior transfers as inputs. No stored links.
    port = setup(h)[-1]
    c = np.expm1(1j * np.sqrt(1 / 3) * opening / 2)[:, None, None]
    u = np.eye(5) + c * ports.P[port] + c.conj() * ports.Q[port]
    e = np.zeros_like(u)
    output = []
    linear = []
    for g in gain:
        gradient = mesh.force(u)
        if tangent:
            # Remove the latest input before the step, then add its
            # first-order channel rotation to the resulting forecast.
            free, _ = mesh.step(u, e, np.zeros_like(g), gradient)
            v = connection.channels(mesh.loops(free))
            angle = np.empty(mesh.size)
            for corners, ids, reverse in mesh.rings:
                angle[corners] = np.where(reverse, -g[ids], g[ids]).sum(1)
            linear.append(
                v
                + angle[:, None]
                * v[:, [1, 0, 3, 2]]
                * np.array([-1 / 9, 1 / 9, 1 / 6, -1 / 6])
            )
        u, e = mesh.step(u, e, g, gradient)
        output.append(connection.channels(mesh.loops(u)))
    return (np.stack(output), np.stack(linear)) if tangent else np.stack(output)


def check_scores(row, model, target):
    full = model["full"]
    additive = model["double"] + model["vacancy"] - model["meeting"]
    assert row["readings"] == full.size == 14904
    assert row["zero_contrast"] == np.sum(abs(full - additive) < 1e-10)
    power = np.vdot(target - full, target - full) / 3
    p = 2 * min(gammainc(full.size / 2, power / 2), gammaincc(full.size / 2, power / 2))
    np.testing.assert_allclose([row["power"], row["two_sided"]], [power, p], atol=1e-8)
    assert row["compatible"] == (p >= ALPHA)
    # QR projection, independently of the reader's SVD.
    X = np.column_stack(
        [model[name].reshape(-1, 4) for name in ("vacancy", "meeting", "double")]
        + [np.ones(full.size // 4)]
    )
    q, r = np.linalg.qr(X)
    assert row["rank"] == 13 and min(abs(np.diag(r))) > 1e-9
    projected = (q @ (q.T @ full.reshape(-1, 4))).reshape(full.shape)
    for key, ref in (
        ("separate", additive),
        ("tangent", model["tangent"]),
        ("flexible", projected),
    ):
        w = full - ref
        size = np.linalg.norm(w)
        z = np.vdot(target - ref, w) / (sqrt(3) * size)
        item = row[key]
        np.testing.assert_allclose(
            [item["norm"], item["expected_z"], item["z"], item["tail"]],
            [size, size / sqrt(3), z, ndtr(-z)],
            rtol=1e-8,
            atol=1e-8,
        )
        assert item["separated"] == (ndtr(-z) < ALPHA)


def test_independent_operators(packets):
    result = json.loads((s.HERE / "mix.json").read_bytes())
    for key, (h, t) in packets.items():
        row = result[key]
        mesh = connection.Mesh(h)
        signed_parts = signed(h, t, mesh.ends, 23)
        d, v, c = [signed_parts[k] for k in "DVC"]
        assert row["moves"] == [np.count_nonzero(g) for g in (d, v, c)]
        # No withheld channel, closing, hand or later offers are available.
        hidden = {k: np.full_like(t[k][:23], np.nan) for k in ("lo", "hi")}
        hidden["lab"] = t["lab"][:23]
        for k in ("lo", "hi"):
            hidden[k][0] = t[k][0]
        args = mix.inputs(h, hidden)
        for got, want in zip(args[2:], (d, v, c), strict=True):
            np.testing.assert_array_equal(got, want)
        actual = mix.predictions(*args)
        opening = t["lo"][0] - t["hi"][0]
        full, linear = native(mesh, h, opening, d + v + c, tangent=True)
        ref = dict(
            full=full,
            tangent=linear,
            meeting=native(mesh, h, opening, c),
            double=native(mesh, h, opening, c + d),
            vacancy=native(mesh, h, opening, c + v),
        )
        for name, p in actual.items():
            np.testing.assert_allclose(p, ref[name], atol=1e-9, rtol=0)
        check_scores(row, ref, t["rate"][1:24])


def test_no_later_comparisons(packets):
    for h, t in packets.values():
        args = mix.inputs(h, t)
        all_rows = mix.predictions(*args)
        # Truncations of the actual delivery, without the target write.
        for cut in (1, 7, 16):
            head, cols = window.through(h, t, cut)
            mesh, d, v, c = mix.sources(head, cols["lab"])
            partial = mix.predictions(mesh, args[1], d, v, c)
            for name, val in partial.items():
                np.testing.assert_allclose(
                    all_rows[name][:cut], val, atol=1e-11, rtol=0
                )


def test_rebuild(packets, monkeypatch):
    def replay(path, book, pin):
        assert (path, book, pin) == (s.JOINT, s.MIX, s.mix_pin())
        for key in KEYS:
            yield key, *packets[key]

    monkeypatch.setattr(s, "verified", replay)
    check_readings(mix.report(), json.loads((s.HERE / "mix.json").read_bytes()))


def joined_from_high_end(h, t):
    # Advance the high-endpoint transfers with the independent reader.
    # Join the three relative fields before taking the two loop traces.
    head, tape = window.through(h, t, 23)
    mesh = field.layout(head)
    parts = signed(head, tape, mesh.pair, 23)
    d, v, c = (parts[k] for k in "DVC")
    opening = tape["lo"][0] - tape["hi"][0]
    start = field.pulses(ports.H[mesh.port], opening / sqrt(12))

    def evolve(gain):
        link = start
        e = np.zeros_like(link)
        for g in gain:
            _, grad = field.loops_and_gradient(mesh, link)
            e = e + g[:, None, None] * field.Y - field.H * grad
            link = link @ field.drift(e)
            yield link

    paths = [evolve(g) for g in (c + d + v, c, c + d, c + v)]
    for full, base, left, right in zip(*paths, strict=True):
        adj = base.swapaxes(-1, -2).conj()
        links = (full, left @ (adj @ right), right @ (adj @ left))
        yield np.stack([field.loops_and_gradient(mesh, u)[0] for u in links])


def test_combined_links(packets, monkeypatch):
    from model.candidate_laws.unison_thread.seat_wave import combine

    with np.load(s.HERE / "measurements.npz", allow_pickle=False) as compact:
        for k, (h, t) in packets.items():
            head, tape = window.through(h, t, 24)
            assert json.loads(compact[k + "_head"].item()) == head
            np.testing.assert_array_equal(compact[k + "_orders"], tape["lab"])
            np.testing.assert_array_equal(
                compact[k + "_offers"], tape["lo"][0] - tape["hi"][0]
            )
            np.testing.assert_array_equal(compact[k + "_loops"], t["rate"][:24])

    def replay(path, book, pin):
        for key in KEYS:
            yield key, *packets[key]

    monkeypatch.setattr(s, "verified", replay)
    report = combine.report()
    check_readings(report, json.loads((s.HERE / "combined.json").read_bytes()))
    for k, (h, t) in packets.items():
        independent = np.stack(list(joined_from_high_end(h, t)), axis=1)
        np.testing.assert_allclose(
            combine.separate(h, t), independent, atol=1e-9, rtol=0
        )
        a, b, c = independent
        record = report[k]
        assert record["first"] < 1e-10
        assert all(record[arm]["separated"] for arm in ["both", "forward", "reverse"])
        u = (b - c)[1:].ravel()
        y = (t["rate"][2:24] - c[1:]).ravel()
        target = (a - c)[1:].ravel()
        basis = np.linalg.qr(np.column_stack([u, target]))[0][:, 1]
        sign = np.sign(basis @ target)
        assert abs(sign * (basis @ y) / sqrt(3) - record["both"]["z"]) < 1e-9
