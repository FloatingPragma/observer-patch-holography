"""An earlier booked payment at 270 or 268 on the existing at25 preparation."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE.parent / "census_native.py"))
N = C["N"]


def prepare(bank, release, reverse, relay):
    payer, payee, end = relay
    assert bank.settled and tuple(bank.stock[[payer, payee, end]]) == (1, 1, 0)
    assert bank.words(payer).tolist() == [3]
    b = N["reserve"](bank, {payer: 1})
    before = b.credit + b.debit
    grant = N["admit"](b, payer, 1)
    if release:
        while b.debit[payer] == 0:
            b.advance(limit=1, reverse=reverse)
            assert not b.settled
        assert b.credit[payee] == bank.credit[payee] + 1
    parked = N["park"](b, payee if release else payer)
    b.advance(reverse=reverse)
    assert b.settled and np.array_equal(b.stock[:-1], bank.stock[:-1])
    assert b.stock[-1] == bank.stock[-1] + 1
    assert list(np.flatnonzero(b.hand != bank.hand)) == ([payer] if release else [])
    assert b.near[payer, b.hand[payer]] == (end if release else payee)
    assert np.array_equal(b.known[31], bank.known[31])
    return b, dict(grant=grant, parked=parked, books=N["words"](b, before))


def collect(relay):
    baseline = C["load"]("census.json.gz")["trials"]
    visits = C["load"]("visits.json.gz")
    all_arms = {}

    def follow(bank, label, arm, reverse):
        if label != "at25":
            return
        row = {}
        for release in (False, True):
            b, log = prepare(bank, release, reverse, relay)
            cases = {}
            for key, ref in baseline[arm].items():
                word = bytes.fromhex(ref["books"].get("31", ""))
                if not word or word[0] % 8 != 3:
                    continue
                run = C["observe"](b, int(key), reverse, visits=True)
                if release:
                    cases[key] = run
                else:
                    assert run == dict(ref, books=ref["books"] | visits[arm][key])
            row["paid" if release else "parked"] = log
            if release:
                assert len(cases) == 24
                row["trials"] = cases
        assert all_arms.setdefault(arm, row) == row
        print(arm, reverse, len(row["trials"]), flush=True)

    assert N["collect"](reporter=25, follow=follow) == C["load"]("../books.json.gz")
    assert all_arms["original"] == all_arms["replaced"]
    return json.dumps(all_arms, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--second"]):
        raise SystemExit("Enable assertions. --second records the reserved relay once.")
    for relay, name in (((270, 221, 327), "books"), ((268, 219, 323), "second")):
        path = HERE / (name + ".json.gz")
        raw = collect(relay)
        if sys.argv[1:] and name == "second":
            with path.open("xb") as out:
                out.write(compress(raw, mtime=0))
        assert decompress(path.read_bytes()) == raw
        print(sha256(raw).hexdigest())
