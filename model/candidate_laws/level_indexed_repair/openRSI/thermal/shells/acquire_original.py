"""Collect deliveries of ordinary pair pages on the 1477 low survey."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PLAN = "8c8b3654f33fb23508ba0b3bdebd7209ba530e48012ba2dbe5c5a17dc2b81fb4"
LAB = run_path(str(HERE / "acquire_third_grant.py"))
FILE = HERE / "original.json.gz"
FOLLOW = HERE / "original_repeat.json.gz"
REPEAT = "f07cb1208467dc88505dac9340311235e1e8bbba2f97148c0f1235601ac7d2c5"
CHALLENGES = (1124, 1021)
RECEIVER = 1233
PLACEMENT = 109797


def acquire(follow=False):
    import numpy as np

    sys.path.insert(0, str(HERE.parents[2]))
    from opening import prepare
    from engine import Settlement
    from continuation import reserve, advance_reserved

    assert sha256((HERE / "ORIGINAL_PLAN.md").read_bytes()).hexdigest() == PLAN
    if follow:
        assert (
            sha256((HERE / "ORIGINAL_REPEAT_PLAN.md").read_bytes()).hexdigest()
            == REPEAT
        )
    sink, links, hand, _, loads, menu, _ = LAB["A"]["load"]()

    def record(bank, cut):
        end = bank.credit + bank.debit
        return [
            [int(u), bank.words(u)[cut[u] :].tobytes().hex()]
            for u in np.flatnonzero(end > cut)
        ]

    def block(bank, grants, back):
        cut = bank.credit + bank.debit
        advance_reserved(bank, grants, reverse=back, limit=0)
        incoming = []
        u = RECEIVER
        while not bank.settled:
            j = int(bank.credit[u])
            advance_reserved(bank, reverse=back, limit=1)
            # A sender cannot receive a page in its issuing half.
            if bank.credit[u] != j:
                assert bank.credit[u] == j + 1
                slot = int(bank.words(u)[-1]) % 8 - 3
                assert 0 <= slot < 3
                payer = int(bank.priority[u, slot])
                incoming.append(
                    [j + 1, payer, bank.page[payer].tolist(), bank.page[u].tolist()]
                )
        return [record(bank, cut), incoming]

    data = []
    challenges = []
    for rev in (False, True):
        for muted in (False, True):
            a = prepare(
                202,
                PLACEMENT,
                stock=1,
                seed=1477,
                mute_fifth=muted,
                reverse_priority=rev,
            )
            assert (
                a.sink == sink
                and a.bea == 5
                and all(
                    list(a.near[u]) == links[u] and a.hand[u] == hand[u] for u in links
                )
            )
            stock = a.stock.copy()
            stock[sorted(loads)] = 0
            for back in (False, True):
                quiet = Settlement(replace(a, stock=stock))
                quiet.advance(reverse=back)
                assert quiet.settled and not len(quiet.tape)
                low = reserve(quiet, menu["low"])
                advance_reserved(low, menu["low"], reverse=back)
                assert low.settled and not low.remaining
                base = record(low, np.zeros_like(low.credit))
                panel = []
                tests = []
                for arm in LAB["ARMS"]:
                    for i, program in enumerate(LAB["PROGRAMS"][:6]):
                        batches = ((arm,) if arm else ()) + program
                        b = reserve(low, [u for g in batches for u in g])
                        rows = [block(b, g, back) for g in batches]
                        assert not b.remaining
                        copies = [
                            [int(u), int(b.page[u, 8])]
                            for u in np.flatnonzero(b.page[:, 8])
                        ]
                        panel.append([list(arm), i, rows, copies])
                        if follow and i >= 2:
                            tests.append(
                                [block(reserve(b, [u]), [u], back) for u in CHALLENGES]
                            )
                row = [rev, muted, a.sources, base, panel]
                if back:
                    assert row == data[-1] and tests == challenges[-1]
                else:
                    data.append(row)
                    challenges.append(tests)
    if follow:
        assert json.loads(decompress(FILE.read_bytes())) == data
        return challenges
    return data


if __name__ == "__main__":
    follow = "--repeat" in sys.argv[1:]
    if not __debug__ or sys.argv[1:] not in (
        [],
        ["--record"],
        ["--repeat"],
        ["--repeat", "--record"],
    ):
        raise SystemExit("Enable assertions. --record creates only a new archive.")
    path = FOLLOW if follow else FILE
    raw = json.dumps(acquire(follow), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    if "--record" in sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
