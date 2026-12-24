"""The multiplicity of an entire delivered transaction record at fixed stop."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np

from ...chime import sphere
from .. import clock_trial
from ..wall_clock import replication
from . import archive, generate, matched, receiver, stock


def read(info, tape):
    m, _, last = stock.groups(info, tape, final_only=True)
    rows = stock.words(info, m)
    t, edges = rows.shape[:2]
    raw = sphere._codes(info).reshape(m.n, t, 3).astype(int)
    high = raw[m.pair[:, 1], :, m.slot[:, 1]].T
    a, b, x, y = rows.transpose(2, 0, 1)
    odd = (a + b) % 2
    np.testing.assert_array_equal(odd, abs(high // 3 % 3 - high % 3))
    bits = (tape["lo"] > tape["hi"]).astype(int)
    np.testing.assert_array_equal(odd * bits, (x > y).astype(int))
    if np.any(tape["lo"] == tape["hi"]):
        raise ValueError("tie")
    # Read the information from the transactions alone. Re-expand only for a codec check.
    compact = (x[odd == 1] > y[odd == 1]).astype(int)
    low = (a + b) // 2
    low[odd == 1] += compact
    np.testing.assert_array_equal(low, x)
    np.testing.assert_array_equal(a + b - low, y)
    active = np.zeros((2, 2, 3), int)
    for parent, children in stock.motifs(m):
        # Number of odd children at EVERY opportunity, including a central miss.
        z = odd[:, [e for i, e, j in children]].sum(axis=1)
        np.add.at(active[len(children) - 1], (odd[:, parent], z), 1)
    witness = None
    for k, (dates, which, flags, words, cases, branches) in last.items():
        if len(dates) != 1 or int(dates[0]) + 1 != t:
            raise ValueError("last contact")
        e = which[0]
        np.testing.assert_array_equal(
            receiver.all_words(m, int(flags[0]), e, rows[-1]), branches[0]
        )
        count = int(odd.sum()) - int(odd[-1, e].sum())
        witness = dict(
            children=k,
            edges=e.tolist(),
            homes=m.pair[e].tolist(),
            quiet_bit=int(flags[0]),
            word=int(words[0]),
            case=int(cases[0]),
            quiet_odd=count + 1,
            exposed_odd=count + 1 + k,
        )
    return dict(
        writes=t,
        slots=t * edges,
        odd=int(odd.sum()),
        free=int((1 - odd).sum()),
        last_odd=int(odd[-1].sum()),
        strict=int((abs(a - b) == 2).sum()),
        contacts=active.tolist(),
        final=witness,
    )


def process(job):
    panel, key, base, row = job
    if base is None:
        _, pin, info, tape, _, _ = replication.deliveries(row)
    else:
        pin = None
        info, tape, _ = clock_trial.read(base, key, row)
    return key, pin, read(info, tape)


def run(root, extra, new):
    cases, pins = {}, {}
    with ProcessPoolExecutor(max_workers=3) as pool:
        for key, pin, row in pool.map(process, archive.jobs(root, extra)):
            if key in cases:
                raise ValueError("duplicate")
            if pin is not None:
                pins[key] = pin, None
            cases[key] = row
    replication.combine(pins, lambda z: len(z))
    # matched.cases checks all transaction words and analogue columns on both arms.
    for key, info, tape, _ in matched.cases(new):
        if key in cases:
            raise ValueError("repeated booking")
        cases[key] = read(info, tape)
    if len(cases) != 176:
        raise ValueError("scope")
    summary = {
        k: np.sum([r[k] for r in cases.values()], axis=0).tolist()
        for k in ("writes", "slots", "strict", "odd", "free", "contacts")
    }
    summary["last"] = [
        sum(1 for r in cases.values() if r["final"] and r["final"]["children"] == k)
        for k in (1, 2)
    ]
    print(summary)
    return dict(summary=summary, cases=cases)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("root", "extra", "new"):
        p.add_argument(arg, type=Path)
    args = p.parse_args()
    report = run(args.root, args.extra, args.new)
    (generate.HERE / "incidence.json").write_text(json.dumps(report, indent=1) + "\n")
