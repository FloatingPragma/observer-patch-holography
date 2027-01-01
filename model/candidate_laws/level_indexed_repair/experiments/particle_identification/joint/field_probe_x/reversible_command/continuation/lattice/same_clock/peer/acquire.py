"""Run both optical mounts with the existing two-reader clock exchange enabled at N and W."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "trials.py"))
N, W, P = T["N"], T["W"], T["P"]
RIG = run_path(str(HERE.parent / "acquire.py"))["RIG"]


def register(base, ids, *, readers=(N, W)):
    """Move both lanes of the first reader's home. Priorities remain physical."""
    first, second = readers
    i = ids[first]
    assert i and i % 2 == 0 and ids[second] % 2 == 1
    assert base.names[0] == 0 and 2 * base.names[base.bea // 2] + 1 == 7
    order = np.arange(base.sink + 1, dtype=np.int32)
    order[[0, 1, i, i + 1]] = [i, i + 1, 0, 1]
    names = base.names.copy()
    names[0], names[i // 2] = names[i // 2], names[0]
    p = base.priority[order]
    opening = replace(
        base,
        names=names,
        near=order[base.near[order]],
        priority=np.where(p < 0, p, order[p]),
        hand=base.hand[order],
        stock=base.stock[order],
        mask=base.mask[order],
        active=base.active[order],
        sources=[int(order[x]) for x in base.sources],
        bea=int(order[ids[second]]),
    )
    mapped = {u: int(order[x]) for u, x in ids.items()}
    assert mapped[first] == 0 and mapped[second] == opening.bea
    assert all(
        opening.address(mapped[u]) == base.address(x)
        for u, x in ids.items()
        if x < base.sink
    )
    return opening, mapped


def initial(label):
    width, sense = map(int, label.split("/"))
    flight, (cut,) = RIG["FORK"]["catch"](
        width, sense, P, True, stop_numbers=(7,), register=register
    )
    base, setup = RIG["commissioned"](cut, N)
    return base, json.loads(json.dumps(flight)), json.loads(json.dumps(setup))


def acquire(label):
    base, flight, setup = initial(label)
    out = {}
    for name, lab, row, _ in T["tours"](label):
        assert (flight, setup) == (lab["flight"], lab["preparation"])
        out[name] = {}
        for arm, windows in T["SETS"][name].items():
            ledger, starts = T["change"](row["tickets"], windows)
            words = T["B"]["books"](ledger, row["offsets"])
            bank = T["B"]["drive"](RIG, base, lab, row, ledger, starts, words)
            assert bank.a.bea == base.ids[W] and base.ids[N] == 0
            signals = {}
            for side, who in enumerate((N, W)):
                history = bank.front[side, : bank.credit[base.ids[who]]].tolist()
                signals[str(who)] = [v - u for u, v in zip([0] + history, history)]
            out[name][arm] = signals
            print(
                label,
                name,
                arm,
                [len(stream) for stream in signals.values()],
                flush=True,
            )
    return out


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record writes only a missing archive.")
    data = {label: acquire(label) for label in ("5/1", "6/-1")}
    assert data["5/1"] == data["6/-1"]
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "marks.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
