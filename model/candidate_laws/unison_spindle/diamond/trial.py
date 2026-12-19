"""Score the displaced field and transfer the meter limits to ball comparisons."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import chi2

from . import records as r, vacuum as vac

MODELS = {
    "field": r.kg.ACTION,
    "native": 0.0,
    "primitive": 1 / 6,
    "zero": r.kg.ACTION,
    "linear": r.kg.ACTION,
}
TAIL = 0.01 / (2 * 5 * (137 + 4))


def prepare(inst):
    cal = r.drive.scales(inst)
    out = []
    for j in (0, 3):
        alpha = inst["alpha"][j]
        err, noise, cert = vac.detector(cal, j, alpha, r.WIDTH)
        out.append((err, noise, cert))
    return cal, out


def stats(n, loss, det):
    out = {}
    for name, sq in loss.items():
        out[name] = dict(
            squared=sq,
            logdet=det[name],
            log_ratio=(loss["native"] - sq - det[name]) / 2,
            small_tail=min(chi2.cdf(sq, n), chi2.sf(sq, n)),
        )
    return out


def score(detectors, mean, linear, y):
    loss = dict.fromkeys(MODELS, 0.0)
    det = loss.copy()
    size = len(y) * 3
    divergence = 0.0
    for ell, (sigma, noise, _) in enumerate(detectors, 1):
        b = r.kg.band(ell)
        lam, U = np.linalg.eigh(noise[:size, :size])
        divergence += (
            (2 * ell + 1) * np.sum(r.kg.ACTION * lam - np.log1p(r.kg.ACTION * lam)) / 2
        )
        for name, scale in MODELS.items():
            expected = {"zero": np.zeros_like(y), "linear": linear}.get(name, mean)
            delta = (y[:, :, b] - expected[:, :, b]) / sigma[None, :, None]
            z = U.T @ delta.reshape(size, -1)
            loss[name] += np.sum(z**2 / (1 + scale * lam[:, None]))
            det[name] += (2 * ell + 1) * np.log1p(scale * lam).sum()
    return dict(n=y.size, divergence=divergence, scores=stats(y.size, loss, det))


def pool(rows):
    def add(field):
        return {k: sum(t["scores"][k][field] for t in rows) for k in MODELS}

    n = sum(t["n"] for t in rows)
    return dict(
        n=n,
        divergence=sum(t["divergence"] for t in rows),
        scores=stats(n, add("squared"), add("logdet")),
    )


def bounds(row, detectors, cal):
    # All paired cuts in the previous electric study, not just the forecast prefix.
    power = np.array([s["mean_power"][0] for s in row["bands"]])
    area = energy = 0.0
    for j, p, (_, _, cert) in zip((0, 3), power, detectors, strict=True):
        f = cert["profile"]
        ell = f["d"]
        floor = p / cal[2][3, j] ** 2
        energy += floor * ell * (ell + 1) / (2 * f["volume"])
        area += floor / f["norm2"]
    action = 6 * r.kg.H * r.kg.ACTION / cal[0]
    return dict(
        cuts=row["cuts"],
        einstein_volume=energy / 4,
        corrected_volume=(energy + area) / 4,
        relative=np.pi * (energy + area) / action,
        record=sum(power) / 3,
        local_price=action * sum(power) / (12 * np.pi),
    )


def verify_power(inst, tape, row):
    """Confirm the electric score on the actual receipts even across BLAS builds."""
    pairs = tape["close"][:-1] / 2 + tape["lo"][1:] / 4 + tape["hi"][1:] / 4
    for ell, band in enumerate(row["bands"], 1):
        y = pairs @ inst["P"][:, r.kg.band(ell)]
        np.testing.assert_allclose((y * y).sum() / 1.5, band["score"], rtol=1.0e-9)


def run(root):
    archive = json.loads((r.drive.HERE / "optics.json").read_bytes())["cases"]
    cases = {}
    for panel, key, info, tape in r.receipts(root):
        inst, mean, linear, obs, diff = r.read(info, tape)
        if not cases:
            cal, detectors = prepare(inst)
            ref = inst["alpha"][:8]
        np.testing.assert_allclose(inst["alpha"][:8], ref, atol=1.0e-10, rtol=0.0)
        np.testing.assert_allclose(
            r.drive.scales(inst)[2], cal[2], atol=1.0e-10, rtol=0.0
        )
        if archive[key]["cuts"] != len(tape["close"]) - 1:
            raise ValueError("wrong duration")
        verify_power(inst, tape, archive[key])
        case = score(detectors, mean, linear, obs)
        cases[key] = dict(
            panel=panel,
            difference=diff,
            **case,
            bounds=bounds(archive[key], detectors, cal),
        )
        print(key, diff, case["scores"]["field"]["small_tail"], flush=True)
    if archive.keys() != cases.keys() or len(cases) != 137:
        raise ValueError("different archive")
    groups = {
        label: pool([row for row in cases.values() if row["panel"] == label])
        for label in ("original", "clock", "validation", "receivers")
    }
    return dict(
        action=6 * r.kg.H * r.kg.ACTION / cal[0],
        scales=MODELS,
        tail=TAIL,
        detector=[d[-1] for d in detectors],
        groups=groups,
        cases=cases,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    report = run(parser.parse_args().root)
    (r.HERE / "trial.json").write_text(
        json.dumps(report, indent=1, allow_nan=False) + "\n"
    )
