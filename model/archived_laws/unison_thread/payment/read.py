"""Use shared label-one comparisons and the two next openings only."""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from ...chime import memory, sphere
from ...unison.candidate import appointments
from . import run


def extract(info, tape, signs):
    """The whole comparison at one origin label per home."""
    if "seed" in info or info["passes"] < 2 or info["stop_flags"][1] != 3:
        raise ValueError("need a continuing receiver record")
    _, pairs, ids, *_ = appointments(info)
    i, j = pairs[0]
    e = int(ids[0])
    slots = memory.chart(info)[2]
    gain = np.zeros(len(ids), dtype="<i4")
    codes = sphere._codes(info)[:, :3].astype(int)
    before, after = codes // 27, codes // 3 % 3
    new = after[:, -1]
    loss = int(((before == 2) & (codes // 9 % 3 == 0)).sum())
    initial = np.array(info["initial_loads"])
    if any((initial == v).sum() - (new == v).sum() != loss for v in (0, 2)):
        raise ValueError("unbalanced pair census")
    for a, peers in enumerate(tape["lab"][0]):
        for slot, b in enumerate(peers):
            if a < b:
                gain[slots[a, info["neighbors"][a].index(b)]] = (
                    after[a, slot] - before[a, slot]
                )
    report = codes[i, 0]
    if tape["lab"][0, i, 0] != j or gain[e] != after[i, 0] - before[i, 0]:
        raise ValueError("wrong first edge")
    field = dict(
        gain=gain,
        lo=tape["lo"][0],
        hi=tape["hi"][0],
        rate=tape["rate"][0],
        close=tape["close"][0],
        next_lo=tape["lo"][1],
        next_hi=tape["hi"][1],
    )
    summary = dict(
        pair=[i, j],
        edge=e,
        first_word=[int(report // v % 3) for v in (27, 9, 3, 1)],
        losses=loss,
        read_homes=np.flatnonzero(signs[0]).tolist(),
        nonzero=np.flatnonzero(gain).tolist(),
        gain=int(gain[e]),
        price=float(gain @ gain) / 12,
        close=float(field["close"][e]),
        next=[float(field[k][e]) for k in ("next_lo", "next_hi")],
        field_sha256=sha256(b"".join(v.tobytes() for v in field.values())).hexdigest(),
    )
    return summary, field


def compare(root, receiver):
    results = {}
    differences = {}
    for name, prefix in (("matched", ""), ("reversed", "reverse-")):
        fields = []
        for case in ("A", "B"):
            key = prefix + case
            results[key], readings = extract(*run.receive(root, key, receiver))
            fields.append(readings)
        a, b = fields
        differences[name] = {
            k: dict(
                size=int(x.size),
                differing=int(np.count_nonzero(x != b[k])),
                max_abs=float(np.max(abs(x - b[k]))),
            )
            for k, x in a.items()
        }
    return dict(
        manifest=run.digest(root / "manifest.json"),
        cases=results,
        differences=differences,
    )


def measure(root):
    first = compare(root, 0)
    if first != compare(root, 79):
        raise ValueError("receivers disagree")
    return first


if __name__ == "__main__":
    print(
        json.dumps(
            measure(Path(sys.argv[1]) if len(sys.argv) > 1 else run.ROOT), indent=1
        )
    )
