"""Open and close the two original donor leads at named local receipt cuts."""

import argparse
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
prior = runpy.run_path(str(HERE.parent / "acquire.py"))
sphere, opening, mounted = (prior[k] for k in ("sphere", "opening", "mounted"))
counts, delta = prior["counts"], prior["delta"]
P, M, J, K = 32676884, 32676894, 32676891, 32676874


def trial(ready, ids, roster, first, asked, mode, pacer):
    allowance = {ids[s]: n for s, n in ((P, 2), (M, 2), (J, 5), (pacer, 4))}
    bank = sphere.reserve(ready, allowance)
    events = []

    def grant(site, n=1):
        before = counts(bank)
        sphere.advance_reserved(bank, {ids[site]: n}, limit=0)
        assert (before == counts(bank)).all()
        events.append(dict(grant=[site, n]))

    def request(site):
        before = counts(bank)
        rc = mounted(bank, [ids[site]])
        assert rc in (0, 8)
        events.append(dict(tryPay=site, status=rc, books=delta(bank, before)))
        return rc

    grant(first)
    assert request(first) == request(J) == 0
    if mode in ("report", "fixed"):
        grant(asked)
        assert request(asked) == 0
        # Same budgets and service slots. Only J can consult its first payer.
        grant(J, 2)
        grant(pacer, 4)
        first_in = int(bank.words(ids[J])[0]) % 8 - 3
        first_payer = roster[str(J)][1][first_in]
        early = mode == "fixed" or first_payer == P
        for u in (J, pacer) if early else (pacer, J):
            for _ in range(3):
                assert request(u) == 0
    else:
        if mode != "empty":
            grant(asked)
        if mode != "hold":
            assert request(asked) == (8 if mode == "empty" else 0)
        # J spent its first payment on K. Count added grants until it pays K again.
        for _ in range(3):
            if request(J) == 8:
                grant(J)
                assert request(J) == 0
    addresses = {int(z) for row in events for z in row.get("books", {})}
    for u in addresses:
        i = ids[u]
        slots = [
            2 * bank.a.names[k // 2] + int(k % 2) for k in bank.a.priority[i] if k >= 0
        ]
        actual = [list(sphere.chart(u)), slots]
        assert roster.setdefault(str(u), actual) == actual
    return dict(first=first, asked=asked, mode=mode, actions=events)


def acquire(width):
    with gzip.open(HERE.parent / "books.json.gz") as source:
        original = json.load(source)
    frames = []
    for priority in (0, 1):
        roster = {}
        mount = prior["MOUNTS"][0]
        ready, ids = opening(
            mount,
            original["reporters"],
            width,
            priority,
            False,
            roster,
            prior["LEADS"][mount[0]],
        )
        pacer = min(u for u in sphere.chart(K) if u != J and not sphere.drain(u // 2))
        assert not counts(ready).any() and pacer not in (J, P, M, K)
        # This consumes fresh copies. None of these price probes feeds a science arm.
        reporters = original["reporters"]
        inventory = prior["inventory"]
        assays = {"blank": inventory(ready, ids, reporters)}
        for first, other in ((P, M), (M, P)):
            copy = sphere.reserve(ready, [ids[first], ids[other]])
            sphere.advance_reserved(copy, [ids[first]], limit=0)
            assert mounted(copy, [ids[first], ids[J]]) == 0
            assays[str(first)] = inventory(copy, ids, reporters)
            sphere.advance_reserved(copy, [ids[other]], limit=0)
            assert mounted(copy, [ids[other]]) == 0
            assays[f"{first}+{other}"] = inventory(copy, ids, reporters)
        trials = []
        for first in (P, M):
            for asked in (P, M):
                for mode in ("empty", "hold", "open"):
                    trials.append(trial(ready, ids, roster, first, asked, mode, pacer))
            other = M if first == P else P
            for mode in ("fixed", "report"):
                trials.append(trial(ready, ids, roster, first, other, mode, pacer))
        observed = {
            z
            for row in trials
            for step in row["actions"]
            for z in step.get("books", {})
        }
        frames.append(
            dict(
                assays=assays,
                priority=priority,
                pacer=pacer,
                roster={z: roster[z] for z in observed},
                trials=trials,
            )
        )
    return frames


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("enable assertions")
    frames = acquire(5)
    assert frames == acquire(9)
    raw = json.dumps(frames, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("The two collars reproduce every exchange in 32 trials.")
