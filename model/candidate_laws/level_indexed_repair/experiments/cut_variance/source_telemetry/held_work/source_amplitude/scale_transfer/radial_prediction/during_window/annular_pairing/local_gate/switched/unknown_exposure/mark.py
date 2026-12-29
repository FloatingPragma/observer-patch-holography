"""Read an independently marked early count at every exterior catcher, then replay the four probes."""

from argparse import ArgumentParser
from array import array
from collections import Counter
from hashlib import sha256
import gzip
from itertools import zip_longest
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from cases import cases, reader, callers  # noqa: E402

native = run_path(str(HERE.parents[3] / "acquire_mid.py"))
radial = native["radial"]


def series():
    out = {}
    old_seed, old_mask = None, None
    witness = {}
    for key, sites, cuts, gates, prior, start, raw in cases():
        seed, mask, arm = key.split("/")
        if seed != old_seed:
            cold = radial["Settlement"](
                radial["prepare"](202, seed=int(seed), stock=4, reverse_priority=True)
            ).advance()
            old_seed, old_mask = seed, None
        if mask != old_mask:
            base = radial["settle"](
                cold,
                [
                    pair[(int(mask) >> i) & 1]
                    for i, pair in enumerate(radial["switches"](cold))
                ],
            )
            assert native["since"](base, native["checkpoint"](cold)) == prior
            old_mask = mask
        early = reader["book"](raw["early"])
        paid, _ = reader["payments"](start, early)
        # Replay the measured admissions in the specified, fixed donor order.
        donors = []
        for h in (0, 2, 4, 6, 26, 30, 62, 64):
            net = sum(n * ((u == h) - (v == h)) for (u, v), n in paid.items())
            assert net >= 0
            donors.extend([h] * net)
        bank = radial["reserve"](
            base, Counter(donors + list(callers)) + Counter({h: 5 for h in gates})
        )

        def mark(amount):
            native["advance"](bank, {h: amount for h in gates}, limit=0)
            positions = native["checkpoint"](bank)
            for h in gates:
                assert bank.funding_log[h, int(positions[h])][-1] == amount
            return positions

        first = mark(2)
        native["cohort"](bank, cuts[8][0], donors)
        assert native["since"](bank, first) == raw["early"]
        last = mark(3)
        # Some equal endpoints carry both markers at the same local version.
        for h in gates:
            if first[h] == last[h]:
                assert bank.funding_log[h, int(first[h])][-2:] == (2, 3)
        marks = [[int(first[h]), int(last[h])] for h in gates]
        native["advance"](bank, callers, limit=0)
        for h in callers:
            native["pay"](bank, array("i", [h]))
        assert native["since"](bank, last) == raw["probes"]
        assert not bank.remaining
        out[key] = marks
        if seed == "1504" and mask == "4" and arm in ("baseline", "coreReversed"):
            witness[arm] = bank
    # All entries from the common opening, including the grant ledger and full
    # message payloads, at the four callers and four actual recipient stations.
    participants = (13, 26, 41, 22, 43, 24, 89, 60)
    checks = {}
    a, b = witness["baseline"], witness["coreReversed"]
    for h in participants:
        digest = sha256()
        n = 0
        for left, right in zip_longest(a.journal(h), b.journal(h)):
            assert left == right
            digest.update(
                json.dumps(left, sort_keys=True, separators=(",", ":")).encode() + b"\n"
            )
            n += 1
        assert {k: v for k, v in a.funding_log.items() if k[0] == h} == {
            k: v for k, v in b.funding_log.items() if k[0] == h
        }
        checks[h] = dict(entries=n, sha256=digest.hexdigest())
    return dict(marks=out, sameEndpointHistories=checks)


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("Assertions required")
    data = json.dumps(series(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "marks.json.gz"
    if args.record:
        dest.write_bytes(gzip.compress(data, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == data
    print(
        "All 224 marked preparations and eight complete endpoint journal equalities verified."
    )
