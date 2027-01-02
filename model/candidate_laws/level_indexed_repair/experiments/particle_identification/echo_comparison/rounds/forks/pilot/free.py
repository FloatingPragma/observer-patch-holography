"""Run an exterior reference and one buyer from opening to settlement."""
from gzip import decompress
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
N, LAB = BASE["N"], BASE["LAB"]
SUPPORT = (376, 321, 441, 437, 504, 579, 506, 581, 439, 508)
PURCHASES = ((317,), (139,), (143,), (139, 317), (143, 317))


def settle(bank, grants, reverse):
    t = N["reserve"](bank, grants)
    start = t.credit + t.debit
    N["A"]["advance_reserved"](t, grants, reverse=reverse)
    assert t.settled
    tickets = [[h, int(start[h]), n] for h, n in sorted(grants.items())]
    for h, version, n in tickets:
        assert t.funding_log[h, version][-1] == n
    return t, dict(tickets=tickets, books=N["words"](t, start),
                   end=[int(t.credit[215]), *map(int, t.known[215])])


def collect():
    arms, roster = {}, {}

    def follow(bank, label, arm, reverse):
        if label != "at25":
            return
        assert bank.a.bea == 71 and bank.settled
        panel = {}
        for mode in ("full", "hole"):
            supply = {h: 1 for h in SUPPORT if mode == "full" or h != 579}
            supply[315] = 2
            opened, setup = settle(bank, supply, reverse)
            cases = {"setup": setup}
            for buyers in PURCHASES:
                name = "+".join(map(str, buyers))
                _, cases[name] = settle(opened, dict.fromkeys(buyers, 1), reverse)
                if not reverse:
                    print(arm, mode, name, cases[name]["end"], cases[name]["books"].get("135"),
                          cases[name]["books"].get("260"))
            for case in cases.values():
                for h in case["books"]:
                    roster[h] = [bank.near[int(h)].tolist(), bank.priority[int(h)].tolist()]
            panel[mode] = cases
        assert arms.setdefault(arm, panel) == panel

    meter = N["collect"](reporter=71, follow=follow)
    assert meter == json.loads(decompress((LAB.parent / "books.json.gz").read_bytes()))
    return json.dumps(dict(arms=arms, roster=roster), sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Require assertions. Use --record only for a new file.")
    BASE["compare"](HERE / "free.json.gz", collect(), bool(sys.argv[1:]))
