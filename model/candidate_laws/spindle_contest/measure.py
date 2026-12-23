"""From two deliveries forecast both answers to the contest."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import numpy as np
from ..spindle_projection import travel as t, scores, channel
from ..unison_spindle.relative_orientation.panel import receive
from .generate import ARMS, KEYS, REVISION


def compare(p, y):
    if not np.all((0 < p) & (p < 1)):
        raise ValueError("boundary probability")
    q = 2 * np.arcsin(np.sqrt(p)) / np.pi
    return dict(
        n=len(y),
        positive=int(y.sum()),
        two=float(p.sum()),
        one=float(q.sum()),
        log_advantage=float(
            np.sum(np.log(np.where(y, p, 1 - p)) - np.log(np.where(y, q, 1 - q)))
        ),
    )


def predict(info, tape, signs):
    g = t.reader.layout(info)
    codes = t.two_codes(g, info)
    d = tape["lo"][:2] - tape["hi"][:2]
    first = t.first(g, codes[0], d[0])
    state = t.memory(first, signs[0], "spindle")
    two = t.second(g, first, codes[1], d[1])
    sel = first.route.read
    before = first.route.matrix[sel] @ t.advance(t.BASE, "spindle")
    p1 = abs(np.sum(t.rays(first.homes[sel]).conj() * before, axis=1)) ** 2
    selected = two.read
    after = (
        two.matrix[selected]
        @ t.advance(state[two.origin[selected]], "spindle")[..., None]
    )[..., 0]
    p2 = abs(np.sum(t.rays(first.homes[selected]).conj() * after, axis=1)) ** 2
    track = t.observations(first, two, state, signs, "spindle")
    np.testing.assert_allclose(
        p2[first.route.hops[two.origin[selected]] > 0],
        track["retained"],
        rtol=0,
        atol=1.0e-12,
    )
    return (
        dict(first=p1, y1=signs[0, sel] > 0, second=p2, y2=signs[1, selected] > 0),
        track,
    )


def summarize(analysis):
    entries, tracking = zip(*analysis, strict=True)
    data = scores.combined(entries)
    a = scores.combined(tracking)
    s = a["negative"]
    return (
        dict(
            first=compare(data["first"], data["y1"]),
            second=compare(data["second"], data["y2"]),
            movers=compare(a["retained"][s], a["y"][s]),
        ),
        a,
        s,
    )


def run(root):
    ledgers = {k: {} for k in ARMS}
    values = {k: [] for k in ARMS}
    reports = 0
    for key in KEYS:
        files = {}
        for arm in ARMS:
            row, packet = receive(root / arm, key)
            info, tape, signs = packet
            if (
                "seed" in info
                or set(info["final_loads"]) >= {0, 2}
                or info["passes"] < 2
            ):
                raise ValueError("need a settled pair of readings")
            for name in ("home.json", "pass.npz"):
                if files.setdefault(name, row["files"][name]) != row["files"][name]:
                    raise ValueError("ordinary record mismatch")
            ledgers[arm][key] = row
            values[arm].append(predict(*packet))
        reports += info["passes"]
    out = dict(ldc=REVISION, bookings=len(KEYS), reports_per_arm=reports)
    for arm in ARMS:
        base = root / arm
        raw = (json.dumps(ledgers[arm], sort_keys=True, indent=2) + "\n").encode()
        (base / "manifest.json").write_bytes(raw)
        summary, a, s = summarize(values[arm])
        out[arm] = dict(
            pin=sha256(raw).hexdigest(),
            memory=sha256(
                (base / "overlay/docs/kernel/weave.js").read_bytes()
            ).hexdigest(),
            **summary
        )
        if arm == "two":
            out["channel"] = channel.bound(
                a["word"][s], a["q"][s], a["retained"][s], a["y"][s], a["home"][s] % 2
            )
    return out


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    opt = p.parse_args()
    print(json.dumps(run(opt.root), allow_nan=False, indent=2))
