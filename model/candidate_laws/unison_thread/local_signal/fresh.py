"""Sequential checks and the joint decision on individual full histories."""

import json
import numpy as np
from scipy.stats import chi2
from . import fresh_run as run, local, settle as s


def innovations(home, **data):
    o, g, f = local.collect(home=home, **data)
    variance, basis = local.axes(home)
    variance[0] = 0
    center = np.zeros(3)
    cov = np.zeros(3)
    errors = []
    forecasts = []
    drive = np.zeros(3)
    for y, transfer, kick in zip(o, g, f, strict=True):
        prediction = (drive + transfer) @ basis
        forecasts.append(prediction @ basis.T)
        residual = y @ basis - (prediction + center)
        errors.append(residual / np.sqrt(3 + cov))
        center += cov / (3 + cov) * residual
        cov = 3 * cov / (3 + cov) + variance
        drive += kick
    return np.asarray(forecasts), np.asarray(errors)


def report(home, **data):
    row = local.test_history(home=home, **data)
    _, z = innovations(home, **data)
    total = float(np.sum(z * z))
    n = z.size
    a = row["charge"]
    return dict(
        home=home,
        **row,
        passes=bool(
            a.get("z0", 0) >= 4
            and abs(a["z1"]) < 4
            and row["plane"]["log_p_bound"] < np.log(0.001)
            and all(abs(r["1"]["z"]) < 4 for r in row["axes"])
        ),
        forecast=dict(
            n=n,
            chi2=total,
            upper=float(chi2.sf(total, n)),
            max=float(np.abs(z).max()),
            over4=int((np.abs(z) >= 4).sum()),
        ),
    )


def packets(view=run.VIEW):
    meta = json.loads((view / "manifest.json").read_bytes())
    if list(meta["cases"]) != list(run.BOOK) or any(
        meta[k] != v for k, v in run.pin().items() if k != "numpy"
    ):
        raise ValueError("different plan")
    for key, info in meta["cases"].items():
        file = view / (key + ".npz")
        h = info["home"]
        prefix = info["initial_prefix"]
        seals = info["seals"]
        if (
            s.digest(file) != info["file"]
            or len(prefix) != h + 1
            or (h > 0 and (any(i != 1 for i in prefix[:-1]) or prefix[-1] == 1))
            or [a["receiver"] for a in seals] != [0, 1279, h]
            or len({a["active_sha256"] for a in seals}) != 1
            or any(a["last_repair"] != info["writes"] for a in seals)
        ):
            raise ValueError("different delivery")
        with np.load(file) as z:
            data = dict(z)
        if (
            len(data["word"]) != info["writes"]
            or data["word"][0, 0] // 27 != prefix[-1]
        ):
            raise ValueError("wrong receiver")
        yield key, h, data


def audit():
    return {key: report(h, **data) for key, h, data in packets()}


if __name__ == "__main__":
    print(json.dumps(audit(), indent=1, allow_nan=False))
