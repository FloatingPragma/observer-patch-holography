"""Reassign the two native clock readers to V and C and replay the controls."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
RIM = (
    HERE.parents[1]
    / "experiments/collective_current/phase_transport/half_rate/independent_time"
)
LAB = run_path(str(RIM / "passive_run.py"))
MIX = run_path(str(HERE / "mix_native.py"))
OLD = MIX["OLD"]
FILE = HERE / "marks.json.gz"


def mount(a, nodes, labels, priority):
    """Keep both lanes and all payer priorities. Put V's whole triangle first."""
    v = nodes[labels[4]]
    assert v % 2 == 0 and a.fallback_collector is None
    perm = np.arange(a.sink + 1, dtype=np.int32)
    perm[[0, 1, v, v + 1]] = [v, v + 1, 0, 1]
    names = list(a.names)
    names[0], names[v // 2] = names[v // 2], names[0]
    at = {k: int(perm[z]) for k, z in nodes.items()}
    pr = priority[perm].copy()
    live = pr >= 0
    pr[live] = perm[pr[live]]
    new = replace(
        a,
        names=names,
        bea=at[labels[1]],
        sources=[],
        mask=np.zeros_like(a.mask),
        near=perm[a.near[perm]],
        priority=pr,
        hand=a.hand[perm],
        stock=a.stock[perm],
        active=a.active[perm],
    )
    assert at[labels[4]] == 0 and new.bea % 2 == 1
    assert all(2 * int(names[at[u] // 2]) + at[u] % 2 == u for u in labels)
    return new, at


def acquire():
    starts = LAB["openings"]()
    old, mix = [
        json.loads(decompress((HERE / f"{base}.json.gz").read_bytes()))
        for base in ("orders", "mix")
    ]
    result = {}
    for level, rev in OLD["PANELS"]:
        base, nodes, units, shifts, _ = LAB["prepare"](level, rev)
        for flip in (0, 1):
            key = f"{level}/{int(rev)}/{flip}"
            labels, orders = old[key]
            priority = base.a.priority[:, ::-1].copy() if flip else base.a.priority
            result[key] = {}
            for idx in OLD["ENROLLED"]:
                amounts, doors = starts[idx]
                local = [(u + v) % 3 for u, v in zip(doors, shifts, strict=True)]
                parent = LAB["FULL"]["launch"](base, nodes, units, amounts, local)
                opening, at = mount(parent.a, nodes, labels, priority)
                source = type(parent)(opening)
                clocks = {}
                for series, run in (("orders", orders), ("mix", mix[key])):
                    for word, expected in run[str(idx)][1].items():
                        received = []

                        def capture(bank):
                            n = int(bank.credit[opening.bea])
                            received.extend(bank.front[1, :n].tolist())

                        if series == "orders":
                            measured, _ = OLD["shot"](
                                LAB["LAB"],
                                source,
                                at,
                                units,
                                labels,
                                rev,
                                word,
                                capture,
                            )
                        else:
                            measured, _ = MIX["trial"](
                                LAB["LAB"], source, at, labels, rev, word, capture
                            )
                        assert measured == expected, (key, idx, word)
                        assert (
                            received and clocks.setdefault(word, received) == received
                        )
                result[key][idx] = clocks
            print("Reproduced", key, flush=True)
    return json.dumps(result, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = acquire()
    if "--record" in sys.argv and not FILE.exists():
        FILE.write_bytes(compress(data, mtime=0))
    assert data == decompress(FILE.read_bytes())
    print(len(data), sha256(data).hexdigest())
