"""Compare three returns on a held-out local detector, allowing arbitrary magnetic readings."""

import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import chi2

from ....wall_balance import power
from .. import listen
from .settle import HERE

H = np.array([[1, -1, 0], [1, 1, -2]], float) / np.sqrt([[2], [6]])
TAIL = 1.0e-5


def power_interval(y):
    size = float((y**2).sum() / 3)
    low, high = power.limits(size, y.size, TAIL)
    if high is None:
        raise ValueError("unexpectedly small power")
    return dict(df=y.size, score=size, lower=3 * low, upper=3 * high)


def projected(sample):
    return H @ sample @ H.T


def compare(samples, signs):
    contrasts = projected(samples)
    x = contrasts[:, 0]
    y = contrasts[:, 1, ::-1] * np.array([1, -1]) * signs[:, None]
    high = power_interval((x + y) / np.sqrt(2))
    low = power_interval((x - y) / np.sqrt(2))
    power_bound = power_interval(samples)
    lower = (high["lower"] - low["upper"]) / 2
    upper = (high["upper"] - low["lower"]) / 2
    floor = 2 * max(0, lower, -upper) / power_bound["upper"]
    return dict(
        plus=high,
        minus=low,
        power=power_bound,
        signed=float((x * y).sum()),
        interval=[lower, upper],
        singular_floor=floor,
        null_floor=floor**2 / 3,
    )


def events(info):
    _, independent = listen.balance.design(info)
    chosen = np.array(independent)
    raw = listen.records.sphere._codes(info).reshape(1280, -1, 3).astype(int)
    q = raw[:, :, -1] // 3 % 3 - np.asarray(info["initial_loads"])[:, None]
    t, h = np.nonzero(q[chosen, 249:].T)
    t += 249
    homes = chosen[h]
    ids, polarities = listen.balance.endpoints(info)
    return t, homes, q[homes, t], ids[homes], polarities[homes]


def load(pilots, root):
    manifest = json.loads((root / "manifest.json").read_bytes())
    if manifest["plan"] != listen.booking.digest(HERE / "PLAN.md"):
        raise ValueError("changed test")
    refs = []
    receipts = []
    for folder, a in (
        ("settlements", "000"),
        ("settlements", "100"),
        ("bypass", "100"),
    ):
        path = pilots / folder
        pin = json.loads((path / "manifest.json").read_bytes())["arms"][a]
        info, report, seals = listen.receive(path, a, pin)
        refs.append((info, report))
        receipts.append(seals)
    data = []
    for j in range(4):
        info, report, seals = listen.receive(root, str(j), manifest["arms"][str(j)])
        base, y = refs[min(j, 2)]
        if info != base:
            raise ValueError("different histories")
        for m in ("lo", "hi"):
            np.testing.assert_array_equal(y[m], report[m])
        receipts.append(seals)
        data.append(report["close"])
    info = refs[0][0]
    for (other, y), flips in zip(refs, [[], [[198, 1722]], [[198, 323], [198, 1722]]]):
        for k in ("initial_loads", "partners", "faces", "ballots", "passes"):
            if other[k] != info[k]:
                raise ValueError("different preparation")

        def choice(d):
            return d["lo"] > d["hi"]

        if np.argwhere(choice(y) != choice(refs[0][1])).tolist() != flips:
            raise ValueError("different comparisons")
        a, b = [
            listen.records.sphere._codes(r).reshape(1280, -1, 3) for r in (info, other)
        ]
        np.testing.assert_array_equal(a[:, 201:], b[:, 201:])
    return info, [y["close"] for _, y in refs], data, receipts


def run(pilots, root):
    info, calibration, readings, receipts = load(pilots, root)
    t, homes, q, slots, side = events(info)

    def signals(data):
        return np.stack([c[t[:, None], slots] * side for c in data], axis=1)

    pilot = signals(calibration)
    det = np.linalg.det(projected(pilot))
    keep = np.argsort(-abs(det), kind="stable")[:2048]
    signs = np.sign(det[keep])
    if not np.all(abs(signs) == 1):
        raise ValueError("pilot determinant zero")
    held = signals(readings)[keep]
    q = q[keep]
    residual = (held.sum(2) - q[:, None]) / 3
    stats = (residual**2).sum(0)
    p = 2 * np.minimum(chi2.sf(stats, len(keep)), chi2.cdf(stats, len(keep)))
    raw = dict(
        t=t[keep] + 1, homes=homes[keep], q=q, held=held, calibration=pilot, keep=keep
    )
    result = dict(
        receipts=receipts,
        eligible=len(t),
        selected=len(keep),
        homes=int(len(set(homes[keep]))),
        gauss_power=stats.tolist(),
        gauss_tail=p.tolist(),
        calibrating_sum=float(abs(det[keep]).sum()),
        comparison=compare(held[:, :3], signs),
        blank=compare(held[:, 1:], signs),
        offsets={
            str(j): dict(
                count=int((q == j).sum()), **compare(held[q == j, :3], signs[q == j])
            )
            for j in (-1, 1)
        },
    )
    return result, raw


if __name__ == "__main__":
    report, raw = run(*map(Path, sys.argv[1:]))
    np.savez_compressed(HERE / "vectors.npz", **raw)
    (HERE / "result.json").write_text(
        json.dumps(report, indent=1, allow_nan=False) + "\n"
    )
    print({k: v for k, v in report.items() if k != "receipts"})
