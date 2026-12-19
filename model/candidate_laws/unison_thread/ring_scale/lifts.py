"""Absolute forecasts for the separate phase lifts at 54 and 55."""

import json
import sys
from math import pi, sqrt, log
from pathlib import Path
import numpy as np
from scipy.stats import chi2

from ...chime import ports, sphere
from ...unison_loom import reader, connection
from ...unison_weave.law import setup
from ..one_write import ordinary, read
from . import settle, pack

HERE = pack.HERE
COUNT = 9
COLS = ("loop55", "loop56", "opening56", "corrected57")


def export(root, dest):
    meta = json.loads((settle.ORIGINAL / "large.json").read_bytes())
    if meta != json.loads((root / "manifest.json").read_bytes()):
        raise ValueError("wrong history")
    sample = ordinary.load(root, settle.KEY, meta["cases"][settle.KEY])
    info, tape, y, se = read.delivered(sample, 397)
    other, meter, sign, alt = read.delivered(sample, 394)
    if se["active_sha256"] != alt["active_sha256"] or info != other:
        raise ValueError("receiver disagreement")
    np.testing.assert_array_equal(y, sign)
    for name in tape:
        np.testing.assert_array_equal(tape[name], meter[name])
    chart = json.loads((pack.VIEW / "chart.json").read_bytes())
    if any(info[k] != v for k, v in chart.items()):
        raise ValueError("chart")
    data = pack.load()["original"]
    for name in tape:
        np.testing.assert_array_equal(tape[name][51:57], data[name])
    pairs = reader.layout(info).pair
    words = (
        sphere._codes(info).reshape(1280, -1, 3)[:, :55].transpose(1, 0, 2).astype(int)
    )

    def column(i, j):
        a, b = pairs[:, i], pairs[:, j]
        matches = tape["lab"][:55, a] == b[None, :, None]
        if not np.all(matches.sum(-1) == 1):
            raise ValueError("missing partner")
        return np.take_along_axis(words[:, a], matches.argmax(2)[:, :, None], axis=2)[
            :, :, 0
        ]

    x, z = column(0, 1), column(1, 0)
    gain = x // 3 % 3 - x // 27
    np.testing.assert_array_equal(gain, z // 27 - z // 3 % 3)
    np.testing.assert_array_equal(gain[51:], data["gain"][:4])
    dest.mkdir(exist_ok=False, parents=True)
    path = dest / "prior.npz"
    np.savez_compressed(
        path,
        ballots=info["ballots"],
        lo=tape["lo"][0],
        hi=tape["hi"][0],
        gain=gain.astype("i1"),
    )
    meta = dict(
        receivers=[se, alt],
        file=pack.s.digest(path),
        view=pack.s.digest(pack.VIEW / "hashes.json"),
    )
    (dest / "prior.json").write_text(json.dumps(meta, indent=1) + "\n")


def forecasts(prior, info, second=False):
    # Forecast using the fixed pre-54 action, contact words and initial pair only.
    mesh = reader.layout(info)
    angle = (prior["lo"] - prior["hi"]) / sqrt(12)
    if second:
        info = dict(info, ballots=prior["ballots"].tolist())
        alt = connection.Mesh(info)
        np.testing.assert_array_equal(alt.ends, mesh.pair)
        p = setup(info)[-1]
        z = np.expm1(1j * angle)[:, None, None]
        u = np.eye(5) + z * ports.P[p] + z.conj() * ports.Q[p]

        def readout(v):
            loops, g = alt.evaluate(v)
            return connection.channels(loops), g

        turn = connection.drift
        gen = connection.Y
    else:
        u = reader.pulses(ports.H[mesh.port], angle)

        def readout(v):
            return reader.loops_and_gradient(mesh, v)

        turn = reader.drift
        gen = reader.Y

    def step(e, g, j):
        return e + prior["gain"][j - 1, :, None, None] * gen - g / 3

    e = np.zeros_like(u)
    for t in range(1, 55):
        e = step(e, readout(u)[1], t)
        if t < 54:
            u = u @ turn(e)
    for k in range(COUNT):
        a = u @ turn(e * (1 + 36 * pi * k))
        loop55, g = readout(a)
        e55 = step(e, g, 55)
        for m in range(COUNT):
            loop56, g = readout(a @ turn(e55 * (1 + 36 * pi * m)))
            yield (
                (k, m),
                (
                    loop55,
                    loop56,
                    connection.central(e55),
                    connection.central(e55 - g / 3),
                ),
            )


def outcomes(source):
    avg = (source["lo"] + source["hi"]) / 2
    return source["rate"][3], source["rate"][4], avg[4], avg[5] - source["gain"][4]


def evaluate(pred, obs, mask):
    columns = (mask[0], mask[0], mask[1], mask[1])
    y = [a[m].ravel() for a, m in zip(obs, columns, strict=True)]
    # Column order is loops twice, then edge averages twice.
    scores = []
    for row in pred.values():
        scores.append(
            [
                float(np.sum((q[m].ravel() - r) ** 2) / 3)
                for r, q, m in zip(y, row, columns, strict=True)
            ]
        )
    scores = np.array(scores)
    pairs = list(pred)

    def summarize(k):
        chis = scores[:, :k].sum(1)
        width = sum(len(v) for v in y[:k])
        margin = (chis - chis[0]) / 2
        index = int(np.argmin(margin[1:]) + 1)
        # Direct pair differences avoid cancellation when two vectors are close.
        matrices = [
            np.array([row[i][columns[i]].ravel() for row in pred.values()])
            for i in range(k)
        ]
        from scipy.spatial.distance import pdist

        d = sum(pdist(a, metric="sqeuclidean") for a in matrices) / 3
        t = int(np.argmin(d))
        a, b = [pairs[int(x[t])] for x in np.triu_indices(len(pairs), 1)]
        return dict(
            width=width,
            nominal_chi2=chis[0],
            tail=float(chi2.sf(chis[0], width)),
            closest_score=pairs[index],
            smallest_advantage=margin[index],
            hardest=[a, b],
            minimum_separation=sqrt(d[t]),
            survivors=[p for p, v in zip(pairs, margin, strict=True) if v <= log(100)],
        )

    return dict(
        first_three=summarize(3),
        all_four=summarize(4),
        degrees=list(map(len, y)),
        chi2_by_column=scores.tolist(),
    )


def report():
    meta = json.loads((HERE / "prior.json").read_bytes())
    if meta["file"] != pack.s.digest(HERE / "prior.npz") or meta[
        "view"
    ] != pack.s.digest(pack.VIEW / "hashes.json"):
        raise ValueError("wrong prior or readings")
    info = json.loads((pack.VIEW / "chart.json").read_bytes())
    with np.load(HERE / "prior.npz") as raw:
        prior = dict(raw)
    preds = dict(forecasts(prior, info))
    if len(preds) != COUNT**2:
        raise ValueError("missing lift")
    diff, alternate = {}, {}
    for key, row in forecasts(prior, info, True):
        gap = [float(np.max(abs(a - b))) for a, b in zip(row, preds[key], strict=True)]
        diff[key] = gap
        alternate[key] = row
    measured = outcomes(pack.load()["original"])
    mesh = reader.layout(info)

    def masks(sites):
        a = np.isin(np.arange(mesh.corners), np.array(info["faces"])[sites])
        b = np.any(np.isin(mesh.pair, sites), axis=1)
        return a, b

    def check(mask):
        ref = evaluate(preds, measured, mask)
        alt = evaluate(alternate, measured, mask)
        for window in ("first_three", "all_four"):
            a, b = ref[window], alt[window]
            if (
                a["survivors"] != b["survivors"]
                or a["closest_score"] != b["closest_score"]
            ):
                raise ValueError("phase choice depends on implementation")
            a["second_advantage"] = b["smallest_advantage"]
        delta = (np.array(ref["chi2_by_column"]) - alt["chi2_by_column"]).cumsum(1)
        ref["maximum_change_log_ratio"] = float(np.max(abs(delta - delta[0])) / 2)
        return ref

    local = masks([397])
    other = tuple(~m for m in masks([394, 397]))
    return dict(
        columns=COLS,
        keys=list(preds),
        maximum_disagreement=np.max(list(diff.values()), axis=0).tolist(),
        nominal_disagreement=diff[0, 0],
        local=check(local),
        other=check(other),
    )


if __name__ == "__main__":
    if len(sys.argv) > 1:
        export(*map(Path, sys.argv[1:]))
    else:
        print(json.dumps(report(), indent=1, allow_nan=False))
