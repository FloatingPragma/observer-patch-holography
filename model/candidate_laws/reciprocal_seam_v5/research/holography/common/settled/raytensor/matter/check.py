"""Three matched tilts cancel the unknown mixed time derivatives of a scalar."""

import argparse
import hashlib
import json
from fractions import Fraction as F
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
ROOT = HERE.parent
SHA = "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
TAIL = 30
# Rest, X-Y, Y+Z and X+Z. The last spatial tilt is the sum of the first two.
TILTS = ((0, (0, 0, 0)), (10, (1, -1, 0)), (9, (0, 1, 1)), (8, (1, 0, 1)))
STATIONS = (0, 55, 50)
W2 = F(32, 49)


def multiplier(lam):
    return 1 + W2 * (18 + lam) / 12


def data(frames):
    """One scalar per frame. No prediction or decoded field enters."""
    rows = []
    for i, tilt in TILTS:
        plate = frames[i]
        gamma, *w = map(F, plate["normal"])
        assert gamma == (F(9, 7) if i else 1)
        assert w == [F(4 * t, 7) for t in tilt]
        n = plate["trials_per_cell"]
        d = float(F(plate["gain"]))
        bank = plate["second_bank" if i else "spatial"]
        y = np.array([bank[k] for k in STATIONS], dtype=np.int64)
        assert y.shape == (3, 7) and np.min(y) >= 0 and (y.sum(axis=1) == n).all()
        diff = y[:, 0] - y[:, 1] + y[:, 3] - y[:, 4]
        # 6 times the even mean minus the centre in normalized activation units.
        scale = 18 / d**2
        value = scale * (np.array([-6, 3, 3]) @ diff) / n
        upper = min(1, d * (float(gamma) + np.linalg.norm(np.array(w, float))))
        rows.append((value, 54 * (scale * upper) ** 2 / n, 12 * scale / n))
    return np.array(rows).T


def estimate(bank, coeff):
    x, var, limit = bank
    c = np.asarray(coeff, float)
    radius = np.sqrt(2 * TAIL * (var @ (c * c))) + 2 * TAIL / 3 * np.max(abs(c) * limit)
    return [round(float(x @ c), 10), np.ceil(1e8 * radius) / 1e8 + 1e-9]


def compare(frames):
    bank = data(frames)
    tilted = np.array([0, 1, 1, -1])
    base = np.array([1, 0, 0, 0])
    rest, held = estimate(bank, base), estimate(bank, tilted)
    residuals = {
        str(lam): estimate(bank, tilted - float(multiplier(lam)) * base)
        for lam in (-18, 0, 2)
    }
    bounds = None
    if abs(rest[0]) > rest[1]:
        a = np.array([-1, 1])
        diff, err = residuals["-18"]
        ratio = (diff + err * a[:, None]) / (rest[0] + rest[1] * a)
        roots = -18 + 12 * ratio / float(W2)
        bounds = [
            float(np.floor(roots.min() * 1000) / 1000),
            float(np.ceil(roots.max() * 1000) / 1000),
        ]
    return {
        "rest": rest,
        "held": held,
        "residual_if_lambda": residuals,
        "lambda_interval": bounds,
    }


def run():
    # Test the station enumeration independently of any answer columns.
    from .. import panel

    path = ROOT / "../../../../../cloud/receipts/level202-r13952/manifest.json"
    src = (ROOT / "receipt.json").read_bytes()
    record = json.loads(src)
    assert record["manifest"] == hashlib.sha256(path.read_bytes()).hexdigest() == SHA
    stations = panel.design()[0][list(STATIONS)]
    v = np.array([7, 7, -7]) / 16
    assert np.array_equal(stations, np.array([0 * v, v, -v]))
    assert record["pilot_words"] == panel.native()
    settings = panel.settings()
    for i, _ in TILTS:
        for kind in ("ray", "mixture"):
            plate = record[kind]["frames"][i]
            assert plate["gain"] == str(settings[i].gain)
            assert plate["normal"] == list(map(str, settings[i].normal))
    return {
        "manifest": SHA,
        "counts_sha256": hashlib.sha256(src).hexdigest(),
        "tail": TAIL,
        "stations": STATIONS,
        "frames": [i for i, _ in TILTS],
        **{kind: compare(record[kind]["frames"]) for kind in ("ray", "mixture")},
    }


if __name__ == "__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--write", action="store_true")
    text = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    out = HERE / "result.json"
    if args.parse_args().write:
        out.write_text(text)
    else:
        assert out.read_text() == text
    print(text, end="")
