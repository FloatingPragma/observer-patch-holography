"""A simultaneous calibration of the two station totals required by exact flight."""

from collections import Counter
import json
import numpy as np

from . import station, drift_run as run

check = station.check
STEP = 1 / 10000
SLACK = 1e-8
B, D = [h for h, _ in run.SITES]


def fringe(h, t):
    ratio = (3 + np.sqrt(5)) / 2
    w = 1 / (1 + ratio)
    a = -1j * (np.pi / 6) * t
    return (
        abs(w + (1 - w) * np.exp(a) + (1 if h % 2 == 0 else -1j) * np.exp(ratio * a))
        ** 2
        / 4
    )


def detector(data, h, send, q, total):
    payload = {k.split("_", 1)[1]: a for k, a in data.items() if k.startswith(f"{h}_")}
    at = np.flatnonzero(payload["sign"][:, 2])
    check(len(at) == 1 and len(payload["word"]) == total, "one sign")
    n = int(at[0]) + 1
    # The outer comparison may continue after this home is read.
    for k in ("word", "other"):
        check(np.all(payload[k][n:] == 40), "activity after cancellation")
    ports, z, y = station.verify({k: a[:n] for k, a in payload.items()}, h, q, send)
    check(np.max(abs(z)) <= 1e-7 + 1e-13, "pulse band")
    p = float(station.prediction(ports, z, h)[0])
    radius = float(np.sum(abs(z)))
    check(abs(fringe(h, n) - p) <= radius + SLACK, "ordinary pulse budget")
    return dict(home=h, q=q, n=n, p=p, radius=radius, sign=y)


def trials(view):
    meta = json.loads((view / "manifest.json").read_bytes())
    check(
        list(meta["cases"]) == list(run.BOOK)
        and all(meta[k] == v for k, v in run.pin().items() if k != "numpy"),
        "registration",
    )
    for key, setting in run.BOOK.items():
        record = meta["cases"][key]
        stamps = record["seals"]
        total = record["writes"]
        path = view / (key + ".npz")
        check(
            total in (192, 193)
            and record["strict"] == 2
            and tuple(record["setting"]) == setting
            and record["file"] == run.s.digest(path)
            and len(record["full"]) == 64,
            "settlement",
        )
        check(
            [x["receiver"] for x in stamps] == [0, 1279, B, D]
            and len({x["active_sha256"] for x in stamps}) == 1
            and all(x["last_repair"] == total < x["seal"] for x in stamps),
            "seal",
        )
        with np.load(path) as z:
            data = dict(z)
        pair = [
            detector(data, h, t, q, total)
            for (h, t), q in zip(run.SITES, setting[1:], strict=True)
        ]
        check(max(r["n"] for r in pair) == total, "settlement label")
        yield key, pair


def outcome(y, p):
    return np.where(y > 0, p, 1 - p)


def likelihood(rows, h):
    y = np.array([r["sign"] for r in rows])
    t = np.array([r["n"] for r in rows])
    p = np.array([r["p"] for r in rows])
    radius = np.array([r["radius"] for r in rows])
    obs = outcome(y, p)
    check(min(obs) > SLACK, "numerical slack")
    ordinary = np.log(obs - SLACK).sum()
    analytic = np.log(outcome(y, fringe(h, t)) - radius - SLACK).sum()

    def upper(offsets, pad):
        prob = fringe(h, t[:, None] + offsets)
        return np.log(
            np.minimum(1, outcome(y[:, None], prob) + radius[:, None] + SLACK + pad)
        ).sum(0)

    offsets = (np.arange(10000) + 0.5) * STEP - (1 if h == B else 0)
    rivals = upper(offsets, 1.5 * STEP)
    ends = upper(np.array([-1, 0]) if h == B else np.array([0, 1]), 0)
    sd = float(np.sqrt((p * (1 - p)).sum()))
    return (
        dict(
            home=h,
            n=len(p),
            positive=int((y > 0).sum()),
            expected=float(p.sum()),
            sd=sd,
            z=float(((y > 0).sum() - p.sum()) / sd),
            maximum_radius=float(radius.max()),
            counts={
                str(n): [int((t == n).sum()), int(((t == n) & (y > 0)).sum())]
                for n in sorted(set(t))
            },
            lower_log_lr=float(ordinary - rivals.max()),
            best_cell=float(offsets[rivals.argmax()]),
        ),
        ordinary - rivals,
        analytic - rivals,
        ordinary - ends,
    )


def score(rows):
    scores = {}
    for k, (h, _) in enumerate(run.SITES):
        detail, v, w, u = likelihood([r[k] for r in rows.values()], h)
        scores[str(h)] = detail
        if not k:
            joined, conservative, endpoints = v, w, u
        else:
            joined += v
            conservative += w
            endpoints += u
    i = int(np.argmin(joined))
    scores["joint"] = dict(
        lower_log_lr=float(joined[i]),
        uniform_pulse_lower=float(conservative.min()),
        leading_cell_B=[-1 + i * STEP, -1 + (i + 1) * STEP],
        endpoints=endpoints.tolist(),
        sign_pairs={
            str(key): v
            for key, v in sorted(
                Counter((a["sign"], b["sign"]) for a, b in rows.values()).items()
            )
        },
    )
    return scores


def report(view=run.VIEW):
    rows = dict(trials(view))
    return dict(
        manifest=run.s.digest(view / "manifest.json"), scores=score(rows), rows=rows
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
