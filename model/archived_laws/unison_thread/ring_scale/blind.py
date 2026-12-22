"""Classify an individual masked receipt. Never difference the observed arms."""

import json
from pathlib import Path
from math import log
import sys
import numpy as np
from scipy.special import ndtr
from scipy.stats import chi2
from ...chime import ports
from ...unison_loom import connection, reader
from ...unison_weave.law import setup
from ..route_audit import read as audit
from . import pack, read

HERE = pack.HERE
ARMS = ("meter", "short")


def preparation():
    with np.load(HERE / "prior.npz") as z:
        prior = dict(z)
    if (
        pack.s.digest(HERE / "prior.npz")
        != json.loads((HERE / "prior.json").read_text())["file"]
    ):
        raise ValueError("wrong opening")
    chart = json.loads((pack.VIEW / "chart.json").read_text())
    return dict(chart, ballots=prior["ballots"].tolist()), prior


def extract(root, dest):
    if pack.s.digest(root / "manifest.json") != pack.s.digest(
        pack.s.HERE / "fork.json"
    ):
        raise ValueError("wrong fork")
    dest.mkdir(exist_ok=False, parents=True)
    chart, prior = preparation()
    records = json.loads((root / "manifest.json").read_text())["cases"]
    view = pack.load()
    seals = {}
    files = {}
    after = None
    for arm in ARMS:
        name = pack.settle.KEY + "-" + arm
        info, x, seals[arm] = audit.receive(root, name, records[name])
        if any(info[k] != v for k, v in chart.items()):
            raise ValueError("wrong view")
        for key in ("lo", "hi"):
            np.testing.assert_array_equal(x[key][0], prior[key])
        np.testing.assert_array_equal(x["gain"][:54], prior["gain"][:54])
        np.testing.assert_array_equal(x["gain"][54], view[arm]["gain"][3])
        if after is None:
            after = x["gain"][55:78].copy()
        np.testing.assert_array_equal(x["gain"][55:78], after)
        np.testing.assert_array_equal(x["rate"][55:57], view[arm]["rate"][4:6])
        path = dest / (arm + ".npz")
        np.savez_compressed(
            path, loop=x["rate"][55:79], opening=(x["lo"][55:79] + x["hi"][55:79]) / 2
        )
        files[path.name] = pack.s.digest(path)
        del info, x
    np.save(dest / "after.npy", after)
    files["after.npy"] = pack.s.digest(dest / "after.npy")
    (dest / "sealed.json").write_text(
        json.dumps(dict(files=files, seals=seals), indent=1) + "\n"
    )


def predict(info, prior, gain, second=False, first=56):
    mesh = reader.layout(info)
    z = (prior["lo"] - prior["hi"]) / np.sqrt(12)
    if not second:
        u = reader.pulses(ports.H[mesh.port], z)
        turn = reader.drift
    else:
        other = connection.Mesh(info)
        np.testing.assert_array_equal(other.ends, mesh.pair)
        p = setup(info)[-1]
        k = np.expm1(1j * z)[:, None, None]
        u = np.eye(5) + k * ports.P[p] + k.conj() * ports.Q[p]
        turn = connection.drift
    e = np.zeros_like(u)
    loops, mean = [], []
    for t in range(1, len(gain) + 2):
        if second:
            a, g = other.evaluate(u)
            y = connection.channels(a)
        else:
            y, g = reader.loops_and_gradient(mesh, u)
        if t >= first:
            loops.append(y)
            mean.append(connection.central(e))
        if t <= len(gain):
            e = e + gain[t - 1, :, None, None] * connection.Y - g / 3
            u = u @ turn(e)
    return dict(loop=np.array(loops), opening=np.array(mean))


def choice(x):
    if x > log(100):
        return "meter"
    if x < -log(100):
        return "short"
    return "unresolved"


def score(pair, obs, mask):
    # Arguments are two forecasts and ONE packet. Orient toward long.
    n = len(obs["loop"])
    out = {}
    for kind, m in mask.items():
        a, b = [p[kind][:, m].reshape(n, -1) for p in pair]
        x = obs[kind][:, m].reshape(n, -1)
        d = a - b
        d2 = np.sum(d * d, axis=1) / 3
        lr = np.sum(d * (x - (a + b) / 2), axis=1) / 3
        res = np.stack([np.sum((x - y) ** 2, axis=1) / 3 for y in (a, b)])
        out[kind] = (x.shape[1], d2, lr, res)
    out["joint"] = tuple(
        a + b for a, b in zip(out["loop"], out["opening"], strict=True)
    )
    totals = {}
    for kind, (size, d2, lr, res) in out.items():
        trace = lr.cumsum()
        z = d2.sum() ** 0.5
        totals[kind] = dict(
            width=n * size,
            separation=z,
            ideal_accuracy=ndtr(z / 2),
            log_ratio=trace[-1],
            verdict=choice(trace[-1]),
            cumulative=trace.tolist(),
            residuals=res.sum(1).tolist(),
            tails=chi2.sf(res.sum(1), n * size).tolist(),
        )
    return totals


def report(root=HERE / "masked"):
    meta = json.loads((root / "sealed.json").read_text())
    for name, h in meta["files"].items():
        if pack.s.digest(root / name) != h:
            raise ValueError("changed data")
    info, prior = preparation()
    view = pack.load()
    mesh = pack.layout()
    c, _ = read.operator(mesh)
    inputs = [
        np.vstack([prior["gain"][:54], view[k]["gain"][3], np.load(root / "after.npy")])
        for k in ARMS
    ]
    change = (inputs[0] - inputs[1])[54]
    np.testing.assert_array_equal(change, c[:, 335])
    homes = np.unique(mesh.pair[change != 0])
    pair = [predict(info, prior, x) for x in inputs]
    second = [predict(info, prior, x, True) for x in inputs]

    def incident(h, exclude=False):
        return dict(
            loop=np.isin(np.arange(mesh.corners), np.array(info["faces"])[h]) ^ exclude,
            opening=np.any(np.isin(mesh.pair, h), axis=1) ^ exclude,
        )

    masks = dict(
        local=incident([397]),
        whole=incident([], True),
        outside=incident([397, *homes], True),
    )

    # Each predicted difference is a cycle. Verify zero cut without
    # retaining any simulator electric matrices.
    def divergence(delta):
        z = np.zeros((mesh.n, 24))
        np.add.at(z, mesh.pair[:, 0], delta.T)
        np.add.at(z, mesh.pair[:, 1], -delta.T)
        return read.peak(z)

    diff = pair[0]["opening"] - pair[1]["opening"]
    report = dict(
        changed_homes=homes.tolist(),
        cut_error=divergence(diff),
        other_cut_error=divergence(second[0]["opening"] - second[1]["opening"]),
        max_prediction_gap={
            k: max(read.peak(a[k] - b[k]) for a, b in zip(pair, second, strict=True))
            for k in pair[0]
        },
    )
    for k in ARMS:
        with np.load(root / (k + ".npz")) as file:
            obs = dict(file)
        out = {}
        for label, mask in masks.items():
            main = score(pair, obs, mask)
            alt = score(second, obs, mask)
            for key, v in main.items():
                v["other_log_ratio"] = alt[key]["log_ratio"]
                v["agree"] = v["verdict"] == alt[key]["verdict"]
            out[label] = main
        report[k] = out
    return report


if __name__ == "__main__":
    if len(sys.argv) > 1:
        extract(*map(Path, sys.argv[1:]))
    else:
        print(json.dumps(report(), indent=1, allow_nan=False))
