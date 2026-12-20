"""Retrospective test of a continuous location for the closing vacancy."""

import json
from flint import arb, ctx
import numpy as np
from ...unison_reply import front, packet
from ..belt import mail_runs
from . import patch, ratio, runs


def time_floor(tolerance="1e-12"):
    # Any unit-vector Gram within tolerance of the checked blocks.
    e = arb(tolerance)
    c = 1 / arb(5).sqrt()
    h = (1 + 2 * c) / 3 - e
    m = (c + e) / h
    noise = 2 * e / h
    # x >= 0, y <= -sqrt(h) x + noise. Minimum possible angle sum.
    deg = 180 / arb.pi()
    acute = m.acos() * deg
    base = (m.acos() + (-h.sqrt() * m + noise).acos()) * deg
    if not (h > 0 and h < 1 and m < 1 and base > 169 and acute > 44):
        raise ValueError("insufficient margin")
    # Calibration uses the regular angular values 144° and 60° for the
    # edge midpoints. Enclose both using the normalization bound in PATCH.md.
    delta = e / ((1 + c) / 2)
    beta = ((((arb.pi() * 4 / 5).cos() - delta) / (1 - delta)).acos()) * deg
    gamma = (((arb(1) / 2 + delta) / (1 - delta)).acos()) * deg
    if not (beta > 144 and gamma < 60 and beta + acute > base):
        raise ValueError("radar scale")
    return dict(
        tolerance=tolerance,
        angle_floor=ratio.bounds(acute)[0],
        clipped_sum_floor=ratio.bounds(base)[0],
        beta_upper=ratio.bounds(beta)[1],
        gamma_lower=ratio.bounds(gamma)[0],
        prompt=ratio.bounds(2 * base / beta)[0],
        common_latency=ratio.bounds(base / (beta - gamma))[0],
    )


def comparison(g, faces):
    if [faces[j] for j in (15, 3, 12)] != [[4, 9, 5], [0, 7, 10], [3, 2, 6]]:
        raise ValueError("unexpected chart")
    c = 1 / np.sqrt(5)
    blocks = []
    for home in (15, 3, 12):
        corners = faces[home]
        np.testing.assert_allclose(
            g[np.ix_(corners, corners)], np.eye(3) * (1 - c) + c, rtol=0, atol=1e-13
        )
        if home != 3:
            blocks.append(g[np.ix_(faces[3], corners)])
    first, last = blocks
    # Each central vertex has opposite signs toward the two far faces,
    # or two negative signs, for every simultaneous choice of endpoints.
    if (
        max(first.max(), last.max()) > c + 1e-13
        or (first.max(1) + last.max(1)).max() > 2e-13
    ):
        raise ValueError("no angular obstruction")
    return [m.tolist() for m in blocks]


def positions(info, signs):
    # No trajectory interpolation, assignment of a hand, or use of an
    # intermediate service time. Each last slot reports its closing load.
    post = front._words(info)[:, :, -1] // 3 % 3
    if len(post) != 177 or not np.all(post[-1] == 1):
        raise ValueError("settlement")
    out = []
    for k in range(171, 174):
        (v,) = np.flatnonzero(post[k - 1] == 0)
        (d,) = np.flatnonzero(post[k - 1] == 2)
        if signs[k - 1, v]:
            raise ValueError("unexpected read")
        out.append(dict(write=k, vacancy=int(v), double=int(d)))
    if [row["vacancy"] for row in out] != [15, 3, 12]:
        raise ValueError("wrong observation")
    return out


def report():
    key = "108"
    i, t, h = next(arm for name, arm in mail_runs.load() if name == key)
    evidence = json.loads(mail_runs.BOOK.read_bytes())["cases"][key]
    book = json.loads((runs.HERE / "patch.json").read_bytes())
    gram = np.array(json.loads(patch.CHART.read_bytes())["gram"])
    if book["chart"] != packet.digest(patch.CHART) or mail_runs.END != 164:
        raise ValueError("calibration")
    with np.load(patch.DATA, allow_pickle=False) as data:
        origin = packet.unpack(data, "sweep-0")[0]
        if origin["faces"] != i["faces"]:
            raise ValueError("incompatible incidence")
    with ctx.workprec(128):
        floors = time_floor()
    return dict(
        key=key,
        receipt=packet.digest(mail_runs.BOOK),
        data=packet.digest(mail_runs.DATA),
        radar=packet.digest(runs.HERE / "patch.json"),
        commitment=evidence["seals"][0]["active_sha256"],
        seals=len(evidence["seals"]),
        settled=len(h),
        held_through=mail_runs.END,
        closes=positions(i, h),
        blocks=comparison(gram, i["faces"]),
        bounds=floors,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
