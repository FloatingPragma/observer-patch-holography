"""Audit the same five intervals at each participant's separate seal."""

import json
from pathlib import Path
import sys
import numpy as np

from . import paths
from ..ranging import packet
from .. import law, run

KEY = "L3-1573002"
HOMES = [507, 505, 458, 459, 456, 504]
EXPECTED = [HOMES + [507], [507], [507], [507, 505], [505, 507]]


def focus(words, peers):
    out = []
    for j, r in enumerate(EXPECTED, 32):
        p = paths.launch(words[j], peers[j], j, r[0])
        if p != ("wait" if len(r) == 1 else (j, 1, tuple(r))):
            raise ValueError("different forward path")
        if len(r) == 1 and words[j, r[0]].tolist() != [70] * 3:
            raise ValueError("different hold")
        if len(r) > 1 and paths.arrive(words[j], peers[j], j, r[-1]) != p:
            raise ValueError("different arrival")
        stations = dict.fromkeys([507] + r)
        out.append(
            dict(
                label=j + 1,
                path=r,
                readings=[
                    [i, peers[j, i].tolist(), words[j, i].tolist()] for i in stations
                ],
            )
        )
    return out


def verify(root):
    meta = packet.pins()
    case = packet.archive.cases()[KEY]
    dest = root / KEY
    if packet.archive.digest(root / "manifest.json") != meta["manifest"] or case[
        "files"
    ] != {f: packet.archive.digest(dest / f) for f in run.booking.FILES}:
        raise ValueError("unknown archive")
    log = json.loads((dest / "home.json").read_bytes())
    with np.load(dest / "pass.npz") as a, np.load(dest / "versions.npz") as b:
        tape, book = dict(a), dict(b)
    law.audit(log, tape, book)
    head, _ = packet.archive.inputs(KEY)
    words, peers, *_ = packet.read(KEY)
    trace = focus(words, peers)
    receipts = []
    for h in [0, 1279, *HOMES]:
        info, meters, _, seal = law.deliver(log, tape, book, h)
        if (
            "seed" in info
            or seal["receiver"] != h
            or seal["active_sha256"] != case["seals"][0]["active_sha256"]
            or (h in (0, 1279) and seal not in case["seals"])
        ):
            raise ValueError("invalid delivery")
        report = packet.extract(head, info, meters)
        np.testing.assert_array_equal(words, report["words"], strict=True)
        np.testing.assert_array_equal(peers, report["peers"], strict=True)
        if focus(report["words"], report["peers"]) != trace:
            raise ValueError("changed trace")
        receipts.append(seal)
    return dict(key=KEY, manifest=meta["manifest"], seals=receipts, trace=trace)


if __name__ == "__main__":
    print(json.dumps(verify(Path(sys.argv[1])), indent=1))
