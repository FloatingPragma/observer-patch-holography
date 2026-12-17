"""Recover transverse electric changes in one material frame from shared counts."""

import json
from fractions import Fraction
from math import sqrt

import numpy as np

from . import compass_map as compass
from . import sky_signal as sky
from .registration import HERE, digest

TAPES = HERE / "sky_orient_tapes.json"
G = 1 / sqrt(5)
C = sqrt((1 - 2 * G) / 3)
RHO = sqrt(1 - C**2)
EPS = 6e-7


def peak(x):
    return float(abs(x).max())


def axes(tape):
    # Listen to the all-open stock experiment. Keep the law's four possible
    # inner products only after checking their bands are disjoint.
    probes = tape["probes"]
    rows = tape["stock"]
    a = compass.stock(rows, probes[:3])
    assert tape["attempts"] == compass.N
    p = np.array(rows) / compass.N
    j = np.eye(12) - 1 / 12
    bank = 2 * np.linalg.eigh(j @ (p + p.T) @ j / 2)[1][:, -a["rank"] :]
    raw = bank @ bank.T
    table = np.array([-1, -G, G, 1])
    gram = table[abs(raw[..., None] - table).argmin(-1)]
    assert peak(raw - gram) < compass.GRAM
    h = gram[np.ix_(probes[:3], probes[:3])]
    b = np.linalg.cholesky(h)
    assert np.linalg.eigvalsh(h)[0] > 0.55
    ref = np.linalg.solve(b, gram[probes[:3]]).T
    assert peak(ref @ ref.T - gram) < 1e-12
    return ref, peak(raw - gram)


def infer(data, probes, attempts):
    def read(counts):
        y = 2 * np.array(counts) / attempts - 1
        assert peak(y) <= 1
        v = np.linalg.solve(probes[:3], y[..., :3].T).T
        # The spare probe never contributes to calibration or inversion.
        return v, peak(v @ probes[3] - y[..., 3])

    p, spare = read(data["pilots"])
    target = (1 + G) * np.eye(3) - G
    gram_error = peak(p @ p.T - target)
    assert gram_error < 3e-6
    normal = p.mean(axis=0) / C
    transverse = (p - p.mean(axis=0)) / RHO
    (a, t), (b, u), (d, z) = data["coincidences"]
    speed, rem = divmod(b - a, u - t)
    start = a - speed * t
    assert speed > 0 and not rem and d == start + speed * z

    signals = {}
    leak = 0.0
    for name, tags in data["records"].items():
        assert len(tags) == 12
        vals = [tags[str(start + speed * k)] for k in range(1, 13)]
        w, r = read(vals)
        leak = max(leak, peak(w @ normal))
        spare = max(spare, r)
        signals[name] = 3 * w @ p.T / (1 + G)
    assert spare < 2.1e-6 and leak < 1e-5
    return {
        "normal": normal.tolist(),
        "transverse": transverse.tolist(),
        "write_offset": start,
        "writes_per_stop": speed,
        "spare_error": spare,
        "pilot_gram_error": gram_error,
        "normal_leakage": leak,
    }, signals


def compare(out, signals, trial, owner, peers):
    worst = delay = swap = filtered = 0.0
    for name, x in signals.items():
        truth = np.array(
            [[float(Fraction(l)) for l in trial[name][owner][j]] for j in peers]
        ).T
        worst = max(worst, peak(x - truth))
        delay = max(delay, peak(x[1:] - truth[:-1]))
        swap = max(swap, peak(x[:, [1, 0, 2]] - truth))
        for arm, j in zip(x.T, peers, strict=True):
            pred = np.array(sky.temporal(arm), float)
            actual = np.array(sky.temporal(trial[name][owner][j]), float)
            filtered = max(filtered, peak(pred - actual))
    assert worst < 7e-6 and filtered < 36 * 7e-6
    out.update(max_error=worst, filtered_error=filtered, swapped=swap, delayed=delay)


def make():
    tape = json.loads(TAPES.read_bytes())
    assert digest(sky.cf.MANIFEST) == tape["manifest_sha256"]
    assert digest(sky.TAPES) == tape["arms_sha256"]
    ref, err = axes(tape)
    rows = tape["receivers"]
    out = {}
    native = []
    decoded = {}
    for owner, d in rows.items():
        out[owner], decoded[owner] = infer(d, ref[tape["probes"]], tape["attempts"])
        native.append(ref[d["slots"]].mean(axis=0) / C)
    # Open the original three-port electric records after the decoder has finished.
    cases = json.loads(sky.TAPES.read_bytes())["cases"]
    for owner, d in rows.items():
        compare(out[owner], decoded[owner], cases[d["case"]], owner, d["peers"])
    turns = np.array([a["normal"] for a in out.values()])
    raw = np.array(native)
    assert (
        np.linalg.matrix_rank(raw) == 2 and abs(raw[0] @ raw[1] - sqrt(5) / 3) < 1e-12
    )
    # Conditional predictions. The four material directions are measured.
    # Displacements of unit length along them have not been observed.
    targets = ref[tape["probes"]]
    forecast = turns @ targets.T
    straight = raw @ targets.T
    spare = np.linalg.solve(targets[:3].T, targets[3])
    assert peak(forecast[:, :3] @ spare - forecast[:, 3]) < 1e-12
    return {
        "conditional_delays": {
            "unit_baselines_along_slots": tape["probes"],
            "direct": straight.tolist(),
            "turned": forecast.tolist(),
            "spare_coefficients": spare.tolist(),
            "smallest_separation_by_slot": abs(forecast - straight)
            .min(axis=0)
            .tolist(),
        },
        "manifest_sha256": tape["manifest_sha256"],
        "tapes_sha256": digest(TAPES),
        "stock_gram_error": err,
        "receivers": out,
        "direct_gram": (raw @ raw.T).tolist(),
        "tagged_gram": (turns @ turns.T).tolist(),
        "least_singular": float(np.linalg.svd(turns, compute_uv=False)[-1]),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2, sort_keys=True))
