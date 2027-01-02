"""Native readout after WORK_FACES, with the registered one-unit controls."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
EXP = run_path(str(HERE / "third_grant.py"))
PLAN = "58c189ce7e6845d0b79af485caf1a1d15f65ee0a87a51ebf26c897f4305c5372"
LOADS = ((9,), (10,), (11,), (3, 7))


def acquire():
    import numpy as np

    sys.path.insert(0, str(HERE.parents[2]))
    from continuation import reserve, advance_reserved
    from engine import Settlement
    from opening import prepare

    L = EXP["LAB"]
    sink, links, hand, _, loads, menu, stored = L["A"]["load"]()
    raw = decompress((HERE / "outside_work.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == EXP["DIGEST"]
    out = []
    for (rev, trial), (priority, earlier) in zip(stored, json.loads(raw), strict=True):
        assert rev == priority
        a = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
        assert a.sink == sink and all(
            list(a.near[u]) == links[u] and a.hand[u] == hand[u] for u in links
        )
        stocks = a.stock.copy()
        stocks[sorted(loads)] = 0
        for back in (False, True):
            initial = Settlement(replace(a, stock=stocks))
            initial.advance(reverse=back)
            assert initial.settled and not len(initial.tape)
            bank = reserve(initial, menu["low"])
            advance_reserved(bank, menu["low"], reverse=back)
            assert bank.settled and not bank.remaining
            prior = L["A"]["words"](trial, "low", False)
            assert all(bank.words(u).tobytes() == prior.get(u, b"") for u in links)

            def play(b, batch):
                cut = b.credit + b.debit
                advance_reserved(b, batch, reverse=back)
                assert b.settled
                return [
                    [int(u), b.words(int(u))[cut[u] :].tobytes().hex()]
                    for u in np.flatnonzero(b.credit + b.debit > cut)
                ]

            panel = []
            for i, (arm, blocks) in enumerate(earlier):
                mode = i % len(L["PROGRAMS"])
                if mode not in (2, 3, 4, 5):
                    continue
                steps = (
                    ([arm] if arm else []) + list(L["PROGRAMS"][mode]) + [(1354, 720)]
                )
                b = reserve(bank, [v for step in steps for v in step])
                assert [play(b, batch) for batch in steps] == blocks
                assert not b.remaining
                extra = []
                for grants in LOADS:
                    branch = reserve(b, {1475: sum(grants)})
                    extra.append([play(branch, {1475: n}) for n in grants])
                    assert not branch.remaining
                panel.append([i, extra])
            if back:
                assert out[-1] == [rev, panel]
            else:
                out.append([rev, panel])
            print("Priority, traversal", rev, back, len(panel) * len(LOADS), flush=True)
    return out


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only missing data.")
    assert sha256((HERE / "JOB_COUNT_PLAN.md").read_bytes()).hexdigest() == PLAN
    raw = json.dumps(acquire(), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    path = HERE / "job_count.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
