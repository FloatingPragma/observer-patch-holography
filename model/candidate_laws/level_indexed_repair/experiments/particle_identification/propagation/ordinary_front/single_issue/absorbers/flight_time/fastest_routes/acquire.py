"""One source issue, two branch reports and an earliest distal receipt."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parents[1] / "capture.py"))["BASE"]
# Source grant and bit, relay spare and door, available inlets, direction bits.
CASES = {
    "both": (1, 1, 1, 138, 3, 6),
    "source held": (0, 1, 1, 138, 3, 6),
    "erased source": (1, 0, 1, 138, 3, 6),
    "one unlabelled": (1, 1, 1, 138, 3, 2),
    "other unlabelled": (1, 1, 1, 138, 3, 4),
    "both unlabelled": (1, 1, 1, 138, 3, 0),
    "gate 229": (1, 1, 1, 138, 2, 6),
    "gate 243": (1, 1, 1, 138, 1, 6),
    "gate both": (1, 1, 1, 138, 0, 6),
    "one via 138": (1, 1, 0, 138, 3, 6),
    "one via 148": (1, 1, 0, 148, 3, 6),
}


def take(level):
    op = BASE["prepare"](level)
    public = {
        2 * i + lane: 2 * int(h) + lane
        for i, h in enumerate(op.names)
        for lane in (0, 1)
    }
    ids = {v: k for k, v in public.items()}
    rows, charts = {}, {}
    for mode, (grant, bit, spare, first, open_inlets, labels) in CASES.items():
        hands = op.hand.copy()
        for u, v in (
            (158, 155),
            (155, first),
            (138, 229),
            (148, 243),
            (229, 252),
            (243, 252),
            (252, 255),
        ):
            hands[ids[u]] = list(op.near[ids[u]]).index(ids[v])
        for reverse in (0, 1):
            priority = op.priority.copy()
            if reverse:
                priority[ids[252]] = priority[ids[252], ::-1].copy()
            stock = op.active.astype(np.int32)
            stock[ids[158]] += grant
            stock[ids[155]] += spare
            stock[ids[255]] = 0
            stock[ids[229]] = bool(open_inlets & 1)
            stock[ids[243]] = bool(open_inlets & 2)
            mask = np.zeros_like(op.mask)
            mask[ids[158]], mask[ids[138]], mask[ids[148]] = bit, labels & 2, labels & 4
            bank = BASE["Settlement"](
                replace(op, stock=stock, hand=hands, mask=mask, priority=priority)
            )
            old = np.zeros_like(bank.credit)
            logs = {}
            for visit in range(1, 6):
                bank.advance(limit=1)
                end = bank.credit + bank.debit
                for i in np.flatnonzero(end != old):
                    u = public[i]
                    charts[u] = [
                        [public.get(j) for j in sides]
                        for sides in (op.near[i], op.priority[i])
                    ]
                    logs.setdefault(u, []).append(
                        [visit, bank.words(i)[old[i] : end[i]].tobytes().hex()]
                    )
                old = end
            rows[f"{mode}/{reverse}"] = logs
    return dict(rows=rows, charts=charts)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    for level in (3, 4, 202):
        buf = json.dumps(take(level), sort_keys=True, separators=(",", ":")).encode()
        file = HERE / f"level{level}.json.gz"
        if sys.argv[1:] and not file.exists():
            with file.open("xb") as f:
                f.write(gzip.compress(buf, mtime=0))
        assert gzip.decompress(file.read_bytes()) == buf
        print(f"All 22 native Level {level} books reproduced.")
