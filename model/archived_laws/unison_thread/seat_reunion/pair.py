"""Verified deliveries and all comparable first releases for the measured reversal."""

import json
from pathlib import Path

import numpy as np

from ...chime import memory, sphere
from .. import window
from ..natural_return.read import follow
from ..route_hand.collect import moves
from ..seat_clock import packet, pulse
from ..seat_hands import read

HERE = Path(__file__).parent
KEY = "1973001"
WINDOW = 63
FOCUS = 1194
MANIFEST = "77455a89aac3bff84e862afc90d8d2196e4ccec6fd6f252cc58dce9da6e81240"
EXCHANGED = "498d7026c36055bbea804cdbc71a44d92d88ce6865bd043ed0f8d7600961f237"


def reversed_delivery(meta):
    # Use the native late replay for the second arm, including every suffix.
    s = pulse.s
    with s.versions.active_reads(s.law.trigger):
        sample = s.law._tag(
            *s.shuttle.simulate(3, pulse.SEED, 0, late=True, exchange=(21, [1796]))
        )
    _, receipt = packet.settle.packet(sample)
    if receipt != meta["receipt"]:
        raise ValueError("different complete replay")
    h, t, sign, seal = s.law.deliver(*sample, 0)
    if "seed" in h or seal != receipt["seals"][0] or h["passes"] < WINDOW:
        raise ValueError("unverified arm")
    head, view = window.through(h, t, WINDOW)
    return head, view, sign[:WINDOW].copy()


def pair():
    if pulse.s.digest(pulse.ROOT / "manifest.json") != MANIFEST:
        raise ValueError("changed pulse manifest")
    meta, local = pulse.read()
    original = json.loads(packet.s.HOLD.read_bytes())["cases"][KEY]
    if original != meta["00"]["receipt"]:
        raise ValueError("different preparation")
    path = HERE / "exchanged.npz"
    if pulse.s.digest(path) != EXCHANGED:
        raise ValueError("changed exchanged delivery")
    with np.load(path, allow_pickle=False) as info:
        head = json.loads(info["head"].item())
        changed = head, {k: info[k] for k in ("lo", "hi", "lab")}, info["sign"]
    arms = [read.packet(read.BASE, KEY), changed]
    for tag, (head, tape, sign) in zip(("00", "10"), arms, strict=True):
        if "seed" in head or head["passes"] != WINDOW:
            raise ValueError("wrong delivery window")
        np.testing.assert_array_equal(local[tag]["sign"][:WINDOW], sign[:, 0])
        np.testing.assert_array_equal(local[tag]["order"][:WINDOW], tape["lab"][:, 0])
        row = meta[tag]
        a, b = row["receipt"]["seals"]
        if (a["receiver"], b["receiver"]) != (0, 1279) or a["active_sha256"] != b[
            "active_sha256"
        ]:
            raise ValueError("different received active comparisons")
        path = pulse.route(head, tape["lab"])
        if (
            not path
            or dict(**path, answer=int(sign[path["t"] - 1, path["j"]])) != row["route"]
        ):
            raise ValueError("different registered route or answer")
    return arms


def paths(head, lab):
    addresses = [
        dict(zip(ns, map(int, ids), strict=True))
        for ns, ids in zip(head["neighbors"], memory.chart(head)[2], strict=True)
    ]
    codes = sphere._codes(head).reshape(len(addresses), -1, 3)
    out = {}
    for i, k in enumerate(head["initial_loads"]):
        if k != 1:
            result = follow(i, k - 1, codes, lab, addresses)
            if result is not None:
                out[i] = result
    return out


def readouts(head, tape):
    forecasts, delta = read.compare(head, tape)
    matched = paths(head, tape["lab"])
    if len(matched) != len(forecasts):
        raise ValueError("incomplete release set")
    probs = {}
    for origin, r in matched.items():
        x = forecasts[r["t"], r["j"]]
        if origin != x["origin"] or r["ambiguous"] != bool(x["like"]):
            raise ValueError("route mismatch")
        probs[origin] = x["p"][0]
    return matched, probs, delta


def census(a, b):
    left, p, _ = a
    right, q, _ = b
    shared = sorted(left.keys() & right.keys())
    common = [o for o in shared if all(left[o][k] == right[o][k] for k in ("t", "j"))]
    affected = [o for o in common if left[o]["t"] >= 21]
    clean = [
        o for o in affected if not left[o]["ambiguous"] and not right[o]["ambiguous"]
    ]

    def compare(ids):
        diff = [o for o in ids if moves(left[o]) != moves(right[o])]
        return dict(
            total=len(ids),
            motion_differs=diff,
            contact_words_differ=[
                o for o in ids if left[o]["events"] != right[o]["events"]
            ],
            changed_reading=sum(abs(p[o] - q[o]) > 1e-7 for o in ids),
            max_difference=max((abs(p[o] - q[o]) for o in ids), default=0.0),
        )

    return dict(
        releases=[len(left), len(right)],
        released_in_both=len(shared),
        same_detector_and_label=len(common),
        before_21=len(common) - len(affected),
        since_21=compare(affected),
        unambiguous=compare(clean),
        earlier_max=max(abs(p[o] - q[o]) for o in common if left[o]["t"] < 21),
    )


def extract(path):
    items, _ = pulse.read()
    h, t, y = reversed_delivery(items["10"])
    np.savez_compressed(path, head=np.array(json.dumps(h, sort_keys=True)), **t, sign=y)
    print(pulse.s.digest(path))


if __name__ == "__main__":
    import sys

    extract(Path(sys.argv[1]))
