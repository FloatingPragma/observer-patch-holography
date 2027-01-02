"""Launch a second grant at 260 on a local receipt and read 215 directly."""
from gzip import decompress
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
N, LAB = BASE["N"], BASE["LAB"]
BUYERS = (143, 174, 178, 225, 219, 264, 319)
EXTRA = (102, 104, 106, 137, 139, 73, 50, 77)


def trial(bank, buyer, active, reverse):
    t = N["reserve"](bank, {buyer: 1, 260: 1})
    start = t.credit + t.debit
    tickets = [N["admit"](t, buyer, 1)]
    seen = []
    before = None
    while not t.settled:
        count = int(t.credit[215])
        t.advance(reverse=reverse, limit=1)
        if t.credit[215] != count:
            assert t.credit[215] == count+1
            seen.append([count+1, *map(int, t.known[215])])
        if before is None and t.credit[260] > bank.credit[260]:
            assert t.credit[260] == bank.credit[260]+1
            before = N["words"](t, start)
            if active:
                tickets.append(N["admit"](t, 260, 1))
    assert before is not None
    return dict(tickets=tickets, before=before, books=N["words"](t, start), readings=seen)


def collect(reporter, buyers):
    past = json.loads(decompress((LAB / "past.json.gz").read_bytes()))
    arms = {}
    roster = {}

    def follow(bank, label, arm, reverse):
        if label != "at25":
            return
        assert bank.a.bea == reporter and bank.settled
        assert past["at25/"+arm] == {
            str(int(u)): [bank.near[u].tolist(), bank.priority[u].tolist(),
                          bank.words(u).tobytes().hex()]
            for u in N["np"].flatnonzero(bank.credit + bank.debit)
        }
        cases = {}
        for buyer in buyers:
            row = [trial(bank, buyer, active, reverse) for active in ((False, True) if reporter == 71 else (False,))]
            cases[str(buyer)] = row
            for sample in row:
                for key in sample["books"]:
                    h = int(key)
                    roster[key] = [bank.near[h].tolist(), bank.priority[h].tolist()]
            if not reverse and arm == "original":
                print(arm, buyer, [s["readings"] for s in row], flush=True)
        assert arms.setdefault(arm, cases) == cases

    meter = N["collect"](reporter=reporter, follow=follow)
    assert meter == json.loads(decompress((LAB.parent / "books.json.gz").read_bytes()))
    return json.dumps(dict(arms=arms, roster=roster), sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Require assertions. Use --record only for a new file.")
    for name, reporter, buyers in (("readings", 71, BUYERS), ("extra", 71, EXTRA),
                                   ("passive", 143, BUYERS + EXTRA)):
        BASE["compare"](HERE / f"{name}.json.gz", collect(reporter, buyers), bool(sys.argv[1:]))
