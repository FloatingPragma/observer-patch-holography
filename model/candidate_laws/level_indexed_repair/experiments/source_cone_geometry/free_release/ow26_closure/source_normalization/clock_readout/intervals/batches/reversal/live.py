"""Trigger two grants at recorded receipts. The controller never waits for a clock step."""

from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "acquire.py"))
LAB = BASE["LAB"]
B, S = BASE["B"], BASE["S"]


def capture(width, reverse):
    from continuation import reserve, advance_reserved

    marks = LAB["LAB"]
    rig = marks["registration"](width, B, S)
    W, _, book, _, roster = marks["SCRIPT"]["instruments"](rig)
    loc = rig["loc"]
    names = BASE["DATA"]["Panel"]().names

    def home(suffix):
        h, = [u for u in names if str(u).endswith(suffix)]
        return h

    policies = {"late": (home("788107"), 8), "other": (home("788122"), 3), "early": (B, 8)}

    def continue_at(start, remaining, policy):
        funding = [loc(W)]*remaining
        bank = reserve(start, funding + [loc(4), loc(12)])
        advance_reserved(bank, funding, limit=0)
        cuts = []
        for (u, n), target in zip((policy, (B, 9)), (4, 12)):
            i = loc(u)
            while bank.credit[i] < n and not bank.settled:
                bank.advance(limit=1, reverse=reverse)
            # Audit only. Neither observer reads the stock or service progress.
            live = bool((bank.stock[:bank.a.sink] > 1).any())
            cuts.append([u, n, target, bank.words(i).tobytes().hex(), live])
            if not live or bank.credit[i] != n:
                return dict(cuts=cuts, failed=True)
            advance_reserved(bank, [loc(target)], limit=0)
        bank.advance(reverse=reverse)
        assert bank.settled and not bank.remaining
        return dict(cuts=cuts, words=book(start, bank),
                    reports=[bank.front[j, :int(bank.credit[i])].tolist()
                             for j, i in ((1, loc(B)), (0, loc(S)))])

    cases = {}
    for key, source in (("0", 7), ("2", LAB["C"])):
        start, made = rig["source_bank"]([source])
        bank = rig["fund"](start, [2]*3)
        opening = [made, book(start, bank)]
        trials = []
        for pre in range(6):
            if pre:
                child = reserve(bank, [loc(W)])
                advance_reserved(child, [loc(W)], reverse=reverse)
                opening.append(book(bank, child))
                bank = child
            trials.append({name: continue_at(bank, 28-pre, policy)
                           for name, policy in policies.items()})
        cases[key] = dict(opening=opening, trials=trials)
    return dict(cases=cases, roster=roster, pair=[B, S], policies=policies)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record once.")
    raw = LAB["PEER"]["encode"](capture(14, False))
    assert raw == LAB["PEER"]["encode"](capture(16, True))
    out = HERE / "live.json.gz"
    if "--record" in sys.argv and not out.exists():
        with out.open("xb") as file:
            file.write(compress(raw, mtime=0))
    assert decompress(out.read_bytes()) == raw
    print(len(raw), len(out.read_bytes()), sha256(raw).hexdigest())
