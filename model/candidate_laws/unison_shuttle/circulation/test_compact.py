"""Independent compact phase contrasts at the last receiver on each sphere."""

from hashlib import sha256
import json

import numpy as np

from .. import records
from . import compact
from .test_growth import oriented, transfers
from .test_sources import HERE, PIN, REST_PIN, ROOT

REPEAT = "d6c008d7a9ad4bdb108312bb9aa0ecf3d83973d9c9ceca20848bc6f769b3270d"
NAMES = ("nominal", "zero", "reverse", "late", "omit")


def inboxes(root, pin, receiver):
    raw = (root / "manifest.json").read_bytes()
    assert sha256(raw).hexdigest() == pin
    receipts = json.loads((root / "receipts.json").read_bytes())
    for key, row in json.loads(raw)["cases"].items():
        if pin == REST_PIN and key != "shuttle/L1-910326/quiet":
            continue
        folder = root / key
        for name, digest in row["files"].items():
            assert sha256((folder / name).read_bytes()).hexdigest() == digest
        log = json.loads((folder / "home.json").read_bytes())
        with np.load(folder / "pass.npz") as t, np.load(folder / "versions.npz") as b:
            info, tape, _, seal = records.deliver(log, dict(t), dict(b), receiver)
        assert seal == receipts[key][1] and seal["receiver"] == receiver
        assert info["passes"] == row["writes"] and info["stop_flags"][-1] != 3
        yield key, info, tape


def contrasts(info, tape):
    _, _, incident, sign, _, low, high = oriented(info)
    C = incident * sign
    gain = transfers(info, tape, low, high)[0]
    closing = tape["close"][:-1] @ C / 6
    mean = (tape["lo"] + tape["hi"]) @ C / 12
    current = gain[:-1] @ C
    # Condition on opening differences, transaction words and closing feedback.
    # Within one parity even the lag uses a distinct uncommitted mean per pair.
    lagged = mean[:-1].copy()
    lagged[0] = 0
    step = np.diff(closing, axis=0, prepend=0)
    x, y = tape["rate"][:, :, 2:].transpose(2, 0, 1)
    cross = x[:-1] * y[1:] - y[:-1] * x[1:]
    dot = x[:-1] * x[1:] + y[:-1] * y[1:]

    def measure(angle, weight=np.sin(closing)):
        return np.sum(weight * (cross * np.cos(angle) + dot * np.sin(angle)), axis=1)

    now = mean[1:]
    return np.stack(
        [
            measure(now),
            measure(0),
            measure(-now),
            measure(lagged, np.sin(step)),
            measure(now - current / 6, current),
        ]
    )


def compare(blocks, report):
    assert set(report) == set(NAMES)
    for parity in (0, 1):
        a = np.hstack([block[:, parity::2] for block in blocks])
        length = np.sqrt(np.diag(a @ a.T))
        z = a.sum(1) / np.where(length > 0, length, 1)
        np.testing.assert_allclose(z, [report[k][parity] for k in NAMES], atol=1e-11)


def test_compact():
    report = json.loads((HERE / "compact.json").read_bytes())
    keys = set()
    for level, root, digest, receiver, n in (
        ("L1", ROOT, PIN, 79, 16),
        ("L2", HERE.parent / "repeat" / "sample", REPEAT, 319, 24),
        (None, HERE.parent / "rest" / "sample", REST_PIN, 79, 1),
    ):
        blocks = []
        for key, info, tape in inboxes(root, digest, receiver):
            block = contrasts(info, tape)
            compare([block], report["cases"][key])
            blocks.append(block)
            keys.add(key)
        assert len(blocks) == n
        if level:
            compare(blocks, report["external"][level])
    assert keys == set(report["cases"])
    family = (len(keys) + len(report["external"])) * len(NAMES) * 2
    assert family == 430
    assert np.isclose(family * 2 * np.exp(-(report["limit"] ** 2) / 2), 0.01)


def test_lag_reflection():
    """Algebra only. Signed amplitudes, one reflected error, fixed closing feedback."""
    _, info, tape = next(inboxes(ROOT, PIN, 79))
    _, _, incident, sign, *_ = oriented(info)
    angle = (tape["lo"] + tape["hi"]) @ (incident * sign) / 12
    angle[0] = 0
    phase = np.exp(-1j * np.cumsum(np.vstack([angle[:1], angle[:-1]]), axis=0))
    h = (-1.0) ** (np.indices(phase.shape).sum(0) // 2)

    def trial(direction):
        other = {k: v.copy() for k, v in tape.items()}
        # Pair 2,3 tests opening 2. Keep the opening contrast unchanged.
        for name in ("lo", "hi"):
            other[name][2, 0] += direction
        z = h.astype(complex)
        z[3, 0] += direction * 1j
        z *= phase
        other["rate"][:, :, 2:] = np.stack([z.real, z.imag], axis=-1)
        return compact.pairs(info, other)["late"][::2]

    np.testing.assert_allclose(trial(0), 0, atol=1e-10)
    altered = trial(1)
    assert abs(altered[1]) > 1e-3
    np.testing.assert_allclose(np.delete(altered, 1), 0, atol=1e-10)
    np.testing.assert_allclose(trial(-1), -altered, atol=1e-10)
