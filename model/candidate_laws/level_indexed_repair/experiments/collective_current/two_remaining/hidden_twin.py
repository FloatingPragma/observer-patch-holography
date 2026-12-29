"""Change one initial door, compare every exterior book and locate first disclosure."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
sample = run_path(str(HERE / "moments_run.py"))
experiment = run_path(str(HERE / "hidden.py"))
lab = run_path(str(HERE / "hidden_run.py"))


def verify(radius, reverse, dist, target, records):
    from engine import Settlement

    constructor = run_path(str(HERE / "gap_cones.py"))["prepare_region"]
    bank, ix = constructor(86107, radius, dist)
    near, inside, _, _ = experiment["chart"]()

    def station(u):
        return 2 * ix[u // 2] + u % 2

    hand = bank.a.hand.copy()
    i = station(experiment["CENTRE"])
    assert hand[i] == 1
    hand[i] = 2
    alternative = Settlement(replace(bank.a, hand=hand))
    exterior = [(2 * h + b, 2 * j + b) for h, j in ix.items() for b in (0, 1)
                if bank.a.active[2 * j + b] and 2 * h + b not in inside]

    def different():
        return {u for u, j in exterior
                if bank.words(j).tobytes() != alternative.words(j).tobytes()}

    def public(u):
        return bank.words(station(u)).tobytes()

    for run in (bank, alternative):
        run.advance(limit=76, reverse=reverse)
    assert not different()
    for u, w in experiment["public_prefix"](records, inside, 76).items():
        assert public(u) == w
    emitters = (123598, 123610, 129330)
    payees = []
    for run in (bank, alternative):
        marks = {u: len(run.words(station(u))) for u in emitters}
        run.advance(limit=1, reverse=reverse)
        payees.append([sorted(near[u][k] for k in run.words(station(u))[marks[u]:])
                       for u in emitters])
    assert payees == [
        [[123593, 123597], [123595, 123605, 123615], [129335, 129341]],
        [[123593, 123595], [123595, 123615], [123597, 129335, 129341]],
    ]
    assert different() == {123595, 123605}
    for run in (bank, alternative):
        run.advance(reverse=reverse)
        assert run.settled
    assert target == bank.fingerprint()
    print(radius, len(exterior), alternative.fingerprint(), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    sys.path.insert(0, str(HERE.parents[2]))
    seed, first, second, records = json.loads(gzip.decompress(lab["FILE"].read_bytes()))[0]
    assert seed == 86107
    dist = sample["region"]["region"]["region"](sample["CENTRE"], 120)
    verify(118, False, dist, first, records)
    verify(120, True, dist, second, records)
