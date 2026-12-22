"""Held-out native read, paired signs, and two finite entropy tangents."""

import json
from math import log, log1p, sqrt
import numpy as np
from ..unison_reply import packet
from . import acquire as A, read as R


def entropy(p):
    return -p * log(p) - (1 - p) * log1p(-p)


def entropy_change(low, high):
    """Increase the high-angle component from weight 1/2. Enclose both slopes."""
    if not 0.5 < high[0] <= high[1] < low[0] <= low[1] < 1:
        raise ValueError("need resolved and ordered native brackets above half")
    p, q = np.array(low), np.array(high)
    avg = (p + q) / 2
    delta = p - q[::-1]
    sign = delta * np.log(avg / (1 - avg))
    tagged = [entropy(q[1]) - entropy(p[0]), entropy(q[0]) - entropy(p[1])]
    return dict(sign=sign.tolist(), label_and_sign=tagged)


def score():
    frozen = A.HERE / "forecast.json"
    panels = json.loads(frozen.read_bytes())["panels"]
    fit = {arm: r for arm, _, r in A.load("fit")}
    rows = {arm: (probe, r) for arm, probe, r in A.load("test")}
    for (route, j, mode, k, ctrl), (probe, r) in rows.items():
        R.check_path(r, route, j, mode, ctrl)
        if (probe is None) != (k < A.N):
            raise ValueError("unexpected threshold")
    predictions = {}
    for spec in A.scans("test"):
        route, j, _, _ = spec
        key = f"{route}/{j}"
        anchor = fit[route, j, "cos", A.N, False]
        bands = R.scan(rows, spec, anchor)
        entries = {}
        for site, obs in zip(R.SITES, bands, strict=True):
            target = panels[key]["on"][str(site)]["native"]
            same = obs[0] <= target[1] + R.EPS and target[0] <= obs[1] + R.EPS
            entries[str(site)] = dict(
                prediction=target, observed=obs.tolist(), overlap=bool(same)
            )
        predictions[key] = entries
    streams = []
    for route in A.ROUTES:
        signs = []
        for k in range(A.N):
            record = rows[route, 0, "cos", k, False][1]
            R.same(fit[route, 0, "cos", A.N, False], record)
            signs.append(record[2][1, R.SITES] > 0)
        streams.append(np.array(signs, int))
    # The first stream reused the feasibility preparation. Preserve the
    # observations but exclude both arms of this pair from inference.
    pilot = [s[0].tolist() for s in streams]
    a, b = [s[1:] for s in streams]
    paired = {}
    for idx, site in enumerate(R.SITES):
        values = [panels[r + "/0"]["on"][str(site)]["brackets"][0] for r in A.ROUTES]
        p = R.difference(*values)
        diff = a[:, idx] - b[:, idx]
        u = max(map(abs, p))
        se = sqrt(u * (1 - u) / len(diff))
        paired[str(site)] = dict(
            short=int(a[:, idx].sum()),
            long=int(b[:, idx].sum()),
            changed=int(np.count_nonzero(diff)),
            n=len(diff),
            change=float(diff.mean()),
            forecast=p,
            se_upper=se,
            agrees=bool(p[0] - 3 * se <= diff.mean() <= p[1] + 3 * se),
        )
    # Match the actual appointment, load and trigger histories, not just totals.
    left, right = [rows["short", j, "native", A.N, False][1] for j in (3, 1)]
    if left[0] != right[0]:
        raise ValueError("different load records")
    for key in ("lab", "rate", "view"):
        R.equal(left[1][key], right[1][key])
    R.equal(left[2] != 0, right[2] != 0)
    R.equal(left[2][0], right[2][0])
    # The label is readable from the raw contrast on the selected seam.
    labels = [float(abs(t["lo"][1, 22] - t["hi"][1, 22])) for _, t, _ in (left, right)]
    if not labels[0] < labels[1]:
        raise ValueError("no separation")
    slopes = entropy_change(
        *[predictions["short/" + str(j)]["6"]["observed"] for j in (3, 1)]
    )
    return dict(
        receipt=packet.digest(A.paths("test")[0]),
        forecast=packet.digest(frozen),
        native=predictions,
        excluded_first_pair=pilot,
        paired=paired,
        labels=labels,
        nats=slopes,
    )


if __name__ == "__main__":
    R.save("score.json", score())
