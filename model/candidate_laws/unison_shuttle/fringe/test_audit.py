"""Independent apparatus checks. Exact replay here is a simulator audit only."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...chime import ports, sphere
from ...unison_loom import connection, reader
from .. import records
from . import probe

HERE = Path(__file__).parent
PIN = "6671baba670eab7bb5fabf2d871af104dabee676346e8ab8c217c4c692e3178a"
ORIGINAL = "997c9651a9c9662f3ee743e649382082b585eb15cc8e807ad4709bafad08b0b3"


def test_detector_controls():
    # Identity, a determinant-one block phase, resolved turns on both blocks.
    phase = [
        np.zeros(5),
        [np.pi * 2 / 3] * 3 + [np.pi] * 2,
        [0, 2 * np.pi / 3, -2 * np.pi / 3, np.pi / 2, -np.pi / 2],
    ]
    circuits = np.exp(1j * np.array(phase))[:, None, :] * np.eye(5)
    rng = np.random.default_rng(3258)
    frame = np.zeros((5, 5), complex)
    for s in (slice(3), slice(3, 5)):
        shape = frame[s, s].shape
        frame[s, s] = np.linalg.qr(
            rng.normal(size=shape) + 1j * rng.normal(size=shape)
        )[0]
    for v in (circuits, frame @ circuits @ frame.T.conj()):
        miss, dark = probe.probabilities(v, v)
        np.testing.assert_allclose(miss, [[0, 0], [0, 0], [1, 1]], atol=1e-13)
        np.testing.assert_allclose(dark, [0, 0.85, 0.5], atol=1e-13)


def transfers(info, tape, pair):
    # Only the high endpoint's actual posted slots. Shuttle uses the low endpoint.
    t = info["passes"]
    code = sphere._codes(info).reshape(80, t, 3).astype(int)
    low, high = pair.T
    slot = (tape["lab"][:, high] == low[:, None]).argmax(axis=-1)
    rhs = code[high, np.arange(t)[:, None], slot]
    return rhs // 27 - rhs // 3 % 3


def detector_probabilities(info, tape):
    """Replay the pinned kick and drift. Re-evaluate the two instruments independently."""
    layout = reader.layout(info)
    mesh = connection.Mesh(info)
    np.testing.assert_array_equal(mesh.ends, layout.pair)
    start = np.sqrt(1 / 3) * (tape["lo"][0] - tape["hi"][0]) / 2
    c = np.expm1(1j * start)[:, None, None]
    link = np.eye(5) + c * ports.P[layout.port] + c.conj() * ports.Q[layout.port]
    electric = np.zeros_like(link)
    last = np.zeros((120, 2))
    for flow in transfers(info, tape, layout.pair):
        old = link
        link, electric = mesh.step(old, electric, flow)
        # Check physical ordering against the generator in this implementation.
        # Opposite orientation conjugates the trace, invisible to both detectors.
        bounce = old.conj().transpose(0, 2, 1) @ link
        miss = np.zeros((120, 2))
        for column, s in enumerate((slice(3), slice(3, 5))):
            theta = np.linalg.eigvalsh(-1j * electric[:, s, s]) / 3
            width = np.ptp(theta, axis=-1)
            assert np.all(abs(width - last[:, column]) <= 8 / 15 + 1e-10)
            last[:, column] = width
            miss[:, column] = 1 - abs(np.exp(1j * theta).mean(axis=1)) ** 2
            tr = bounce[:, s, s].diagonal(axis1=1, axis2=2).mean(axis=1)
            np.testing.assert_allclose(
                miss[:, column], 1 - abs(tr) ** 2, atol=1e-10, rtol=0
            )
        traces, _ = reader.loops_and_gradient(layout, link)
        dark = (5 - traces[:, 0] - traces[:, 2]) / 10
        yield np.r_[miss.ravel(), dark]


def test_every_recorded_count():
    root = HERE / "sample"
    original = HERE.parent / "twins" / "sample"
    raw = (root / "manifest.json").read_bytes()
    matched = (original / "manifest.json").read_bytes()
    manifest = json.loads(raw)
    assert sha256(raw).hexdigest() == PIN
    assert sha256(matched).hexdigest() == manifest["native"] == ORIGINAL
    assert manifest["cases"] == json.loads(matched)["cases"]
    assert manifest["trials"] == 4096
    assert len(manifest["cases"]) == 32
    for key, info, tape in records.cases(original):
        _, start, arm = key.split("/")
        rng = np.random.default_rng([int(start[3:]), 31871, "ab".index(arm)])
        path = root / key / "counts.npz"
        assert sha256(path.read_bytes()).hexdigest() == manifest["measurements"][key]
        with np.load(path) as reports:
            assert set(reports.files) == {"misses", "dark", "roots"}
            miss, dark = reports["misses"], reports["dark"]
        t = info["passes"]
        assert miss.shape == (t, 120, 2) and dark.shape == (t, 42)
        actual = np.c_[miss.reshape(t, 240), dark]
        # All independent uniforms in the declared order, including zero outcomes.
        for p, observed in zip(detector_probabilities(info, tape), actual, strict=True):
            draws = rng.random((282, 4096))
            np.testing.assert_array_equal(
                np.count_nonzero(draws < p[:, None], axis=1), observed
            )


def test_joint_limits_from_delivered_counts():
    """Rebuild pooled contrasts and check the exact binomial tails at their endpoints."""
    from scipy.stats import binom
    from . import journal, read

    data = json.loads((HERE / "result.json").read_bytes())
    assert data["manifest"] == PIN and data["shots"] == 4096 and data["steps"] == 2372
    guard_tail = 0.0025 / (2372 * 240)
    terminal_tail = 0.00125 / (32 * 240 * 2)
    panel = {}
    for key, info, _, counts in journal.cases():
        _, start, arm = key.split("/")
        row = data["cases"][start][arm]
        codes = sphere._codes(info)
        # Both homes change together. Count each actual transfer once.
        moves = np.count_nonzero(codes // 27 != codes // 3 % 3) // 2
        assert moves == row["moves"]
        miss = counts["misses"].astype(int)
        worst = miss.max(axis=(0, 1))
        top = np.array(row["guard_limit"])
        np.testing.assert_allclose(binom.cdf(worst, 4096, top), guard_tail, rtol=1e-9)
        assert np.all(top < read.GUARD) and row["guarded"]
        m = miss[-1]
        lo, hi = read.cp(m, terminal_tail)
        np.testing.assert_allclose(
            binom.sf(m[m > 0] - 1, 4096, lo[m > 0]), terminal_tail, rtol=1e-9
        )
        np.testing.assert_allclose(binom.cdf(m, 4096, hi), terminal_tail, rtol=1e-9)
        assert np.all(lo[m == 0] == 0) and np.all(hi <= top)
        degree = np.bincount(np.ravel(info["faces"]))
        v = np.sum(counts["dark"][-1] / 4096 * (12 / degree))
        k = np.sum(m / 4096 * [2.7, 1.8])
        low = np.sum(read.lower(lo) - lo * [2.7, 1.8])
        high = np.sum(read.upper(hi) - hi * [2.7, 1.8])
        panel.setdefault(start, []).append((moves, np.array([k + low, k + high, v, v])))
    deltas = []
    for pair in panel.values():
        (n1, more), (n2, fewer) = sorted(pair, key=lambda r: -r[0])
        assert n1 > n2
        deltas.append(more - fewer[[1, 0, 3, 2]])
    assert len(deltas) == 16
    # Each arm contributes 120 links per block, 12 pentagons and 30 hexagons.
    k2 = 120 * (2.7**2 + 1.8**2)
    v2 = 12 * (12 / 5) ** 2 + 30 * 2**2
    margin = np.sqrt(np.array([k2, k2, v2, v2]) * np.log(800) / (16 * 4096))
    expected = np.mean(deltas, axis=0) + margin * [-1, 1, -1, 1]
    np.testing.assert_allclose(
        data["pooled"]["K"] + data["pooled"]["V"], expected, rtol=1e-12
    )
