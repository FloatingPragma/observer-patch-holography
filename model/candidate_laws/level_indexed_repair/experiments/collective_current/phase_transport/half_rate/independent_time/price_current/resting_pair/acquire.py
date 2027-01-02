"""Price, release and restore independently prepared captures on separate copies."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parents[1] / "passive_run.py"))
from continuation import reserve, advance_reserved  # noqa: E402

SETUPS = (
    ((65163, 65165), (65252, 64786), "receipts.json.gz"),
    ((64784, 65248), (64791, 65201), "second.json.gz"),
)
CASES = (1, 12, 54, 71, 84, 3)
ARMS = ((0, 0), (1, 0), (0, 1), (1, 1))


def experiment(base, nodes, units, shifts, case, rev, flip, which, rim=None):
    sites, payers, _ = SETUPS[which]
    amounts, doors = R["openings"]()[case]
    hot = R["FULL"]["launch"](
        base,
        nodes,
        units,
        amounts,
        [(a + b) % 3 for a, b in zip(doors, shifts, strict=True)],
    )
    a = hot.a
    readers = sorted(nodes)
    traps = [nodes[w] for w in sites]
    assert all(a.stock[w] >= 1 for w in traps) and traps[0] % 2 == traps[1] % 2
    donors = [nodes[w] for w in payers]
    recipients = [list(map(int, a.near[w])) for w in donors]
    holes = sum(recipients, [])
    assert (
        len(set(holes)) == 6
        and set(traps) <= set(holes)
        and all(a.stock[w] >= 1 for w in holes)
    )
    cold = np.minimum(a.stock, 1)
    cold[holes] = 0
    priority = a.priority[:, ::-1].copy() if flip else a.priority
    initial = type(hot)(
        replace(a, stock=cold, mask=0 * a.mask, sources=[], priority=priority)
    )
    assert initial.advance(reverse=rev).settled
    load = {j: int(v - 1) for j, v in enumerate(a.stock) if v > 1}
    load[traps[1]] = int(a.stock[traps[1]])
    if rim is not None:
        load[nodes[rim]] = load.get(nodes[rim], 0) + 3

    def page(bank, cut):
        return [bank.words(nodes[w])[cut[nodes[w]] :].tobytes().hex() for w in readers]

    def capacity(bank, previous):
        return tuple(t.tobytes() for t in (bank.stock, bank.hand, bank.sent - previous))

    def spend(bank, grants):
        trial = reserve(bank, grants)
        advance_reserved(trial, grants, reverse=rev)
        assert trial.settled and not trial.remaining
        return trial

    arms = []
    matched = {}
    for flags in ARMS:
        prepare = {}
        for v, u, neighbors, occupied in zip(
            traps, donors, recipients, flags, strict=True
        ):
            assert v in neighbors
            if occupied:
                prepare[u] = 3
            else:
                prepare.update({w: 1 for w in neighbors if w != v})
        start = spend(initial, prepare)
        expect = np.minimum(a.stock, 1)
        expect[traps] = flags
        assert np.array_equal(expect, start.stock) and np.array_equal(
            a.hand, start.hand
        )
        cut = start.credit + start.debit
        before = page(start, 0 * cut)
        probes = []
        for pair in product((1, 2), repeat=2):
            grants = dict(zip(traps, pair, strict=True))
            test = reserve(start, grants)
            advance_reserved(test, grants, limit=0)
            # Only the two cold traps can pay in this service.
            test.advance(
                limit=1 + int(test.progress[0] % 2 != traps[0] % 2), reverse=rev
            )
            assert int(test.debit.sum() - start.debit.sum()) <= 4
            jobs = (test.debit - start.debit)[traps].tolist()
            if jobs == [1, 1]:
                end = capacity(test, start.sent)
                assert matched.setdefault("probe", end) == end
            probes.append(
                [
                    pair,
                    {w: z for w, z in zip(readers, page(test, cut), strict=True) if z},
                ]
            )
        free = spend(start, load)
        missing = {w: 1 for w, q in zip(traps, flags, strict=True) if not q}
        final = spend(free, missing) if missing else free
        end = capacity(final, start.sent)
        assert matched.setdefault("final", end) == end
        arms.append(
            [
                flags,
                before,
                probes,
                page(free, cut),
                page(final, free.credit + free.debit),
                int(free.stock[-1]),
                int(final.stock[-1]),
            ]
        )
        if which:
            # Try a single late grant at each site, including the wrong one.
            tests = []
            for w in traps:
                trial = spend(free, {w: 1})
                same = capacity(trial, start.sent) == end
                delta = page(trial, free.credit + free.debit)
                tests.append(
                    [
                        same,
                        int(trial.stock[-1]),
                        {
                            j: word
                            for j, word in zip(readers, delta, strict=True)
                            if word
                        },
                    ]
                )
            arms[-1].append(tests)
    return readers, arms


def acquire(which):
    rows = []
    for rev in (False, True):
        base, nodes, units, shifts, _ = R["prepare"](202, rev)
        for flip in (False, True):
            for case in CASES:
                readers, arms = experiment(
                    base, nodes, units, shifts, case, rev, flip, which
                )
                rows.append([rev, flip, case, readers, arms])
                print(rev, flip, case, flush=True)
    return json.dumps(rows, separators=(",", ":")).encode()


if __name__ == "__main__":
    if (
        not __debug__
        or len(sys.argv) < 2
        or sys.argv[1] not in ("first", "second")
        or sys.argv[2:] not in ([], ["--record"])
    ):
        raise SystemExit(
            "Use first or second, optionally --record for a missing archive."
        )
    which = int(sys.argv[1] == "second")
    FILE = HERE / SETUPS[which][-1]
    raw = acquire(which)
    if sys.argv[2:]:
        with FILE.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(FILE.read_bytes())
    print(sha256(raw).hexdigest())
