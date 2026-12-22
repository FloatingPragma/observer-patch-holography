"""Read only verified active signs after fixing the two-pulse response."""

import json
from math import log
from pathlib import Path
import sys
import numpy as np
from scipy.stats import binomtest
from . import grid, read, remote, rate, mixed, prepare
from .. import law

HERE = prepare.HERE


def raw_check(root, prefix, group):
    name = prefix[:2]
    src = read.ROOT / f"{grid.SEED}-{name}"
    with (
        np.load(root / (prefix + "-pass.npz")) as f,
        np.load(src / "pass.npz") as original,
    ):
        tape = dict(f)
        grid.verify_meter(tape, dict(original), int(prefix[-2]), int(prefix[-1]))
    log0 = json.loads((src / "home.json").read_bytes())
    pred = None
    for key, r in group:
        path = root / (key + ".npz")
        if prepare.digest(path) != r["file"]:
            raise ValueError("different versions")
        with np.load(path) as data:
            sample = log0, tape, dict(data)
        law.audit(*sample)
        for i, h in enumerate((0, 79)):
            head, observed, ans, label = law.deliver(*sample, h)
            if (
                ans[20, 0],
                label["active_sha256"],
                label["local_sha256"],
                label["seal"],
            ) != (r["sign"], r["active"], r["local"][i], r["end"][i]):
                raise ValueError("wrong custody")
            if pred is None:
                pred = remote.polynomial(
                    head, {k: observed[k] for k in ("lo", "hi", "lab")}
                )
    return pred


def data(path, root=None):
    meta = json.loads(path.read_bytes())
    if any(meta[k] != v for k, v in grid.pin().items()) or list(meta["cases"]) != list(
        grid.TREATMENTS
    ):
        raise ValueError("changed instrument")
    if len({(s, j, i) for s, _, j, i, _, _ in grid.TREATMENTS.values()}) != len(
        grid.TREATMENTS
    ):
        raise ValueError("reused stream")
    seen = set()
    groups = {}
    for key, trial in meta["cases"].items():
        if abs(trial["sign"]) != 1 or trial["file"] in seen:
            raise ValueError("invalid trial")
        seen.add(trial["file"])
        groups.setdefault(key[:5], []).append((key, trial))
    book = json.loads((HERE / "grid.json").read_bytes())
    if book["plan"] != meta["selection"]:
        raise ValueError("unregistered settings")
    counts = {}
    for arm, rows in book["groups"].items():
        plus = []
        for row in rows:
            name = row["key"]
            group = groups[name]
            if len(group) != grid.N:
                raise ValueError("missing trial")
            if root is not None:
                c, z, p = raw_check(root, name, group)
                np.testing.assert_allclose(
                    np.r_[c, z, p],
                    np.r_[np.array(row["real"]) + 1j * np.array(row["imag"]), row["p"]],
                    atol=1e-9,
                    rtol=0,
                )
            plus.append(sum(v["sign"] == 1 for k, v in group))
        counts[arm] = plus
    return book, counts


def pair(z):
    return [float(z.real), float(z.imag)]


def coefficient(book, counts):
    x, y = np.array(book["magnitudes"])
    weights = mixed.weights(x, -y)
    widths = [
        float(
            np.linalg.norm(u) * np.sqrt(log(800) / (2 * grid.N))
            + read.PAD * abs(weights).sum()
        )
        for u in (weights.real, weights.imag)
    ]
    estimates = {
        arm: pair((weights * np.reshape(y, (5, 5))).sum() / grid.N)
        for arm, y in counts.items()
    }
    predicted = {}
    for r in (0, 0.8, 1):
        for arm, rows in book["groups"].items():
            c, z = remote.model(rows)
            amplitudes = np.column_stack(
                [
                    remote.amplitude(c, z, r),
                    remote.amplitude(
                        c, z, np.full(11, r), np.linspace(-np.pi, np.pi, 11)
                    ),
                ]
            )
            result = weights.ravel() @ abs(amplitudes) ** 2
            if np.ptp(abs(result - result[0])) > 1e-10:
                raise ValueError("phase dependence")
            if str(r) in predicted:
                np.testing.assert_allclose(
                    predicted[str(r)], pair(result[0]), atol=1e-10, rtol=0
                )
            predicted[str(r)] = pair(result[0])
    return dict(expected=predicted, measured=estimates, half_width=widths)


def report(path=HERE / "trials.json", root=None):
    book, counts = data(path, root)
    panel = {}
    for arm, rows in book["groups"].items():
        panel[arm] = [
            dict(
                setting=s["key"],
                plus=k,
                expected=grid.N * s["p"],
                tail=float(binomtest(k, grid.N, s["p"]).pvalue),
            )
            for s, k in zip(rows, counts[arm], strict=True)
        ]
    estimates = {}
    for free in (False, True):
        scopes = {
            arm: rate.Clock(rows, counts[arm], free, n=grid.N).project()
            for arm, rows in book["groups"].items()
        }
        a, b = (scopes[arm]["possible"] for arm in remote.ARMS)
        estimates["unknown" if free else "native"] = dict(
            **scopes, pm_minus_pp=rate.contrast(a, b)
        )
    return dict(
        source=prepare.digest(path),
        settings=grid.pin(),
        counts=panel,
        models=estimates,
        mixed=coefficient(book, counts),
    )


if __name__ == "__main__":
    raw = Path(sys.argv[1]) if len(sys.argv) > 1 else None
    print(json.dumps(report(root=raw), indent=1, allow_nan=False))
