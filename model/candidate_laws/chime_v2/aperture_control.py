"""Offline sensitivity checks on the same signed pulses. No simulated replacements."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.sparse.csgraph import shortest_path

from . import pulse, pulse_read, relay

OUTPUT = Path(__file__).with_suffix(".json")


def _flights(raw):
    a, off, blank = raw["center"].transpose(1, 0, 2)
    launch = raw["jobs"][:, 0]
    after = np.arange(len(a))[:, None] > launch

    def first(signal):
        valid = (abs(signal) > relay.THRESHOLD) & after
        if not valid.any(0).all():
            raise ValueError("retain failures before reporting interval ratios")
        return valid.argmax(axis=0)

    trigger = first(raw["trigger"])
    reply = first(a - off)
    columns = np.arange(len(launch))
    if (
        np.any(reply <= trigger)
        or not np.array_equal(np.sign(raw["trigger"][trigger, columns]), raw["signs"])
        or not np.array_equal(np.sign((a - off)[reply, columns]), raw["signs"])
    ):
        raise ValueError("unmatched trip")
    window = after[1:] & (np.arange(1, len(a))[:, None] <= reply)
    return window, dict(
        trips=len(launch),
        increments=int(window.sum()),
        passive_triggers=int(
            ((abs(blank - off) > relay.THRESHOLD) & after).any(0).sum()
        ),
        prelaunch_hits=int(
            ((abs(raw["trigger"]) > relay.THRESHOLD) & ~after).any(0).sum()
        ),
        delay_pairs=np.unique(
            np.stack([trigger - launch, reply - launch], 1), axis=0
        ).tolist(),
    )


def _clock(raw, window, weights):
    values = (
        np.einsum("tij,i->tj", raw["timer"], weights[raw["mask"]])
        * raw["signs"]
        / pulse.KICK
    )
    increments = (values[1:] + values[:-1]) / 2
    adjusted = increments - values[:1]
    totals = (adjusted * window).sum(0)
    rows = []
    jobs = raw["jobs"]
    for dest in dict.fromkeys(jobs[:, 1].tolist()):
        group = jobs[:, 1] == dest
        starts = np.unique(jobs[group, 0])
        samples = [totals[group & (jobs[:, 0] == t)] for t in starts]
        means = np.array([np.mean(x) for x in samples])
        rows.append(
            dict(
                destination=dest,
                starts=starts.tolist(),
                mean_integrals=means.tolist(),
                standard_errors=[
                    float(x.std(ddof=1) / np.sqrt(len(x))) for x in samples
                ],
                ratio=float(means[0] / means[1]),
            )
        )
    return dict(
        raw_nonpositive=int(((increments <= 0) & window).sum()),
        baseline_nonpositive=int(((adjusted <= 0) & window).sum()),
        baseline_nonpositive_totals=int((totals <= 0).sum()),
        settings=rows,
    )


def _replay(log, repeat):
    name = "repeat.npz" if repeat else "relay.npz"
    with np.load(pulse.ROOT / name) as f:
        raw = dict(f)
    primary = relay.analyze(log, raw, repeat)
    window, info = _flights(raw)
    centre, peers = relay.settings(log, repeat)
    w = relay.weight(log, centre)
    hops = shortest_path(
        abs(pulse.matrix(log)), directed=False, indices=centre, unweighted=True
    )
    signed = _clock(raw, window, w)
    np.testing.assert_allclose(
        [row["ratio"] for row in signed["settings"]],
        [row["baseline_ratio"] for row in primary["settings"]],
        rtol=1e-12,
    )
    return dict(
        info,
        sender=centre,
        corners=int(np.count_nonzero(w)),
        radius_hops=int(max(hops[w != 0])),
        negative_weight=float(w[w < 0].sum()),
        relay_weights=w[peers].tolist(),
        signed=signed,
        sender_only=_clock(raw, window, np.arange(len(w)) == centre),
        absolute=_clock(raw, window, abs(w) / abs(w).sum()),
    )


def _strips(log):
    with np.load(pulse.ROOT / "probe.npz") as data:
        _, nodes, g, f = pulse_read.extract(log, data)

    def read(sl):
        result = pulse_read.compare(g[..., sl].mean(-1), f[..., sl].mean(-1))
        return dict(
            scale=float(result["scale"]),
            q=result["clock_q"][1:].tolist(),
            q_from_travel=result["q_from_travel"][1:].tolist(),
        )

    first, second = read(slice(0, 16)), read(slice(16, 32))
    return dict(
        destinations=nodes[1:],
        full=read(slice(None)),
        first=first,
        second=second,
        cross_difference_12=(np.array(first["q"]) - second["q_from_travel"]).tolist(),
        cross_difference_21=(np.array(second["q"]) - first["q_from_travel"]).tolist(),
    )


def audit():
    hashes = {
        name: sha256((pulse.ROOT / name).read_bytes()).hexdigest()
        for name in ("home.json", "probe.npz", "relay.npz", "repeat.npz")
    }
    log = json.loads((pulse.ROOT / "home.json").read_text())
    return dict(
        payloads=hashes,
        original=_replay(log, False),
        repeat=_replay(log, True),
        strips=_strips(log),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = audit()
    text = json.dumps(result, allow_nan=False, indent=2) + "\n"
    if args.write:
        OUTPUT.write_text(text)
    print(text, end="")
