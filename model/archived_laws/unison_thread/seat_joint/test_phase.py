"""Independent probability, receipt and hand-stream audit of the 110 measurement."""

from hashlib import sha256
from io import BytesIO
import json
from math import comb, log, pi, sqrt
from zipfile import ZipFile

import numpy as np
import pytest
from scipy.linalg import expm
from scipy.special import xlogy

from model.candidate_laws.chime import ports
from model.candidate_laws.unison import versions
from model.candidate_laws.unison_loom import connection
from model.candidate_laws.unison_weave.law import setup
from model.candidate_laws.unison_thread import law
from model.candidate_laws.unison_thread.seat_joint.test_joint import HERE, ref

pytestmark = pytest.mark.usefixtures("archive_arithmetic")

VIEW = HERE / "phase_view"
HOMES = [0, 319, 105, 107, 110]


def forecasts():
    # Evolve the ten experimental settings together. The only varied turn
    # occurs after link initialization, on a contact with zero load change.
    info, _, codes, _, tape, _ = ref.original()
    mesh = connection.Mesh(info)
    _, _, _, port = setup(info)
    a, b = mesh.ends.T
    assert (a[310], b[310]) == (105, 107)
    angles = (tape["lo"] - tape["hi"]) / sqrt(12)
    z = angles[2, 310]
    trials = np.array([z, -z, *np.arange(-7, 8, 2) * pi / 8])
    reset = np.array([1, 0, 0, 1, 0], complex) / sqrt(2)
    wave = np.tile(reset[:, None], (320, 1, len(trials)))
    generator = ports.H[1] + ports.H[ports.OPPOSITE[1]]
    generator[3:, 3:] += (1 + (3 + sqrt(5)) / 2) * np.eye(2)
    step = expm(-1j * pi / 6 * generator)
    initial = np.zeros((480, 5, 5), complex)
    probs = np.full((21, 320, 10), np.nan)
    fire = ((codes // 27 != codes // 3 % 3).any(2)) & (codes[:, :, 2] // 3 % 3 == 1)
    powers = np.stack([expm(1j * x * ports.H[port[310]]) for x in trials])
    for t, order in enumerate(tape["lab"]):
        left = (order[a] == b[:, None]).argmax(axis=1)
        right = (order[b] == a[:, None]).argmax(axis=1)
        v = codes[t, a, left].astype(int)
        gain = v // 3 % 3 - v // 27
        swap = ((v // 27 + v // 9 % 3) % 2 == 1) & (gain != 0)
        c = np.expm1(1j * angles[t])[:, None, None]
        turn = np.eye(5) + c * ports.P[port] + c.conj() * ports.Q[port]
        if t == 0:
            link = turn.copy()
            electric = initial
        wave = step @ wave
        # Only contacts that are next at BOTH peers can be processed.
        slot = np.zeros(320, int)
        while slot.min() < 3:
            ready = np.flatnonzero((slot[a] == left) & (slot[b] == right))
            assert len(ready) > 0
            if t == 2 and 310 in ready:
                assert left[310] == right[310] == 2 and v[310] == 40 and not swap[310]
                wave[105] = np.einsum("nij,jn->in", powers, wave[105])
                wave[107] = np.einsum("nji,jn->in", powers.conj(), wave[107])
                slot[[105, 107]] += 1
                ready = ready[ready != 310]
            wave[a[ready]] = turn[ready] @ wave[a[ready]]
            wave[b[ready]] = connection.adj(turn[ready]) @ wave[b[ready]]
            move = ready[swap[ready]]
            wave[a[move]], wave[b[move]] = (
                connection.adj(link[move]) @ wave[b[move]],
                link[move] @ wave[a[move]],
            )
            slot[a[ready]] += 1
            slot[b[ready]] += 1
        if t == 3:
            assert fire[t, 110] and order[110, 2] == 105 and codes[t, 110, 2] == 12
            dephased = (abs(wave[110, 0]) ** 2 + abs(wave[110, 3]) ** 2) / 2
        probs[t] = probability(wave)
        wave[fire[t]] = reset[:, None]
        link, electric = mesh.step(link, electric, gain)
    return trials, fire, probs, dephased, wave, step


def probability(wave):
    # The Born test on odd homes has a relative i in the detector.
    phase = np.where(np.arange(320) % 2, -1j, 1)[:, None]
    return abs(wave[:, 0] + phase * wave[:, 3]) ** 2 / 2


def background():
    # One independent legal replay supplies the full common delivery,
    # including the loop and closing meters absent from the short prefix.
    info, tape, book = law.simulate(2, ref.SEED, late=True)
    for k, v in ref.original()[4].items():
        assert np.array_equal(tape[k], v)
    assert np.array_equal(ref.original()[3], book["hand"][:21])
    h = sha256(json.dumps(info, sort_keys=True).encode())
    for k in sorted(tape):
        copy = tape[k].copy()
        if k in ("lo", "hi"):
            copy[2, 310] = 0
        h.update(k.encode())
        h.update(copy.tobytes())
    return h.hexdigest(), info, tape, book["seal"]


def draws(i, p):
    u = np.random.default_rng([ref.SEED, 638, 187, i]).random(len(p))
    return np.where(u < p, 1, -1)


def check_delivery(i, record, hand, pairs, p, fire, wave, step, info, tape, seals):
    """Rebuild the full commitment chain for one fresh draw in each arm."""
    arm = i // 128
    expected = np.zeros((int(seals.max()), 320), dtype="i1")
    expected[:21] = hand
    # The final sharp signs consume the next 320 draws, in seal order.
    h = wave.copy()
    prob = list(p[fire][:, arm])
    for label in range(22, int(seals.max()) + 1):
        h = step @ h
        prob.extend(probability(h)[seals == label, arm])
    sampled = draws(i, prob)
    offset = int(fire.sum())
    for label in range(22, int(seals.max()) + 1):
        stop = seals == label
        limit = offset + int(stop.sum())
        expected[label - 1, stop] = sampled[offset:limit]
        offset = limit
    assert offset == len(sampled)
    readings = {k: v.copy() for k, v in tape.items()}
    readings["lo"][2, 310], readings["hi"][2, 310] = pairs
    flags = info["stop_flags"]
    with versions.active_reads(law.trigger):
        replay = versions.Versions(info, flags[0], expected)
        for t, codes in enumerate(ref.original()[2]):
            replay.repair(
                codes,
                *(readings[k][t] for k in ("lo", "hi", "rate", "close")),
                flags[t + 1],
                readings["lab"][t],
            )
        book = replay.finish()
    book["law"] = np.array(law.LAW)
    digest = sha256(book["active_root"].tobytes()).hexdigest()
    for s in record["seals"]:
        assert digest == s["active_sha256"]
        assert s["local_sha256"] == book["local_root"][s["receiver"]].tobytes().hex()
    total = sha256(json.dumps(info, sort_keys=True, separators=(",", ":")).encode())
    for mapping in (readings, book):
        for k in sorted(mapping):
            v = mapping[k]
            total.update(str((k, v.shape, v.dtype.str)).encode())
            total.update(v.tobytes())
    assert total.hexdigest() == record["full"]


def manifest():
    meta = json.loads((VIEW / "manifest.json").read_bytes())
    for key, name in (
        ("phase", "PHASE_PLAN.md"),
        ("probabilities", "prediction.json"),
        ("reader", "predict.py"),
    ):
        assert meta[key] == sha256((HERE / name).read_bytes()).hexdigest()
    original = json.loads((HERE / "view/manifest.json").read_bytes())
    for name in ("joint", "admission", "kernel", "source", "prior", "collider"):
        assert meta[name] == original[name]
    rows = meta["cases"]
    assert list(rows) == [f"{i:04}" for i in range(1280)]
    assert len({row["full"] for row in rows.values()}) == 1280
    return rows


def audit():
    angles, fire, p, d, wave, step = forecasts()
    assert fire.sum() == 935 and fire[3, 110]
    assert p[fire].min() >= 0 and p[fire].max() <= 1
    issue = json.loads((HERE / "prediction.json").read_bytes())
    np.testing.assert_allclose(
        [[r["phase"], r["probability"], r["dephased"]] for r in issue],
        np.column_stack([angles, p[3, 110], d]),
        rtol=0,
        atol=1e-12,
    )
    common, info, tape, seals = background()
    centre = (tape["lo"][2, 310] + tape["hi"][2, 310]) / 2
    rows = manifest()
    yes = np.zeros(10, int)
    target = np.flatnonzero(fire.ravel()).tolist().index(3 * 320 + 110)
    probs = p[fire]
    with ZipFile(VIEW / "recordings.zip") as archive:
        assert archive.namelist() == [k + ".npz" for k in rows]
        for i, (key, row) in enumerate(rows.items()):
            arm = i // 128
            assert row["setting"] == [arm, i] and row["common"] == common
            assert row["writes"] == 21
            assert [s["receiver"] for s in row["seals"]] == HOMES
            assert len({s["active_sha256"] for s in row["seals"]}) == 1
            for s in row["seals"]:
                assert s["first"] == 0 and s["last_repair"] == 21
                assert s["last_receipt"] + 1 == s["seal"] == seals[s["receiver"]]
            raw = archive.read(key + ".npz")
            assert sha256(raw).hexdigest() == row["file"]
            with np.load(BytesIO(raw)) as payload:
                hand, pairs = payload["hand"], payload["offers"]
            np.testing.assert_allclose(
                pairs,
                centre + sqrt(3) * angles[arm] * np.array([1, -1]),
                rtol=0,
                atol=1e-12,
            )
            assert np.array_equal(abs(hand), fire)
            actual = hand[fire]
            expected = draws(i, probs[:, arm])
            assert np.array_equal(actual, expected)
            assert hand[3, 110] == expected[target]
            yes[arm] += hand[3, 110] == 1
            if i % 128 == 0:
                check_delivery(
                    i, row, hand, pairs, p, fire, wave, step, info, tape, seals
                )
    return yes, angles, p[3, 110], d


def test_110_predictions_and_delivery():
    yes, angles, p, dephased = audit()
    published = json.loads((HERE / "phase.json").read_bytes())
    assert published["n"] == 1280 and published["writes"] == 26880
    assert len(published["table"]) == len(yes) == 10
    failures = []
    for j, row in enumerate(published["table"]):
        assert row["n"] == 128 and row["yes"] == yes[j]
        np.testing.assert_allclose(
            [row["phase"], row["probability"], row["dephased"], row["rate"]],
            [angles[j], p[j], dephased[j], yes[j] / 128],
            rtol=0,
            atol=1e-12,
        )
        mass = np.array(
            [
                comb(128, s) * float(p[j]) ** s * (1 - float(p[j])) ** (128 - s)
                for s in range(129)
            ]
        )
        exact = mass[mass <= mass[yes[j]] * (1 + 1e-12)].sum()
        assert abs(exact - row["probability_test"]) < 1e-11
        if exact < 0.005:
            failures.append(j)
    assert failures == published["failures"]
    success = int(yes[0] + yes[1])
    hyper = np.array(
        [
            comb(128, x) * comb(128, success - x) / comb(256, success)
            for x in range(success + 1)
        ]
    )
    fisher = hyper[hyper <= hyper[yes[0]]].sum()
    assert abs(fisher - published["original_pair_two_sided"]) < 1e-12

    def log_probability(chance):
        return np.sum(xlogy(yes, chance) + xlogy(128 - yes, 1 - chance))

    positive = angles > 0
    common = yes.sum() / 1280
    directions = np.where(
        positive, yes[positive].mean() / 128, yes[~positive].mean() / 128
    )
    assert abs(published["threshold"] - log(60)) < 1e-14
    for null, probs in (
        ("common", common),
        ("direction", directions),
        ("dephased", dephased),
    ):
        score = log_probability(p) - log_probability(probs)
        assert abs(score - published["log_e"][null]) < 1e-10
        assert bool(score > log(60)) == published["passes"][null]
