"""Run the native B and S pair, retaining all signed words and both credit series."""

from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
DATA = run_path(str(HERE.parent / "books.py"))
B = 25
S, = [h for h in DATA["Panel"]().names if str(h).endswith("788060")]


def capture(width, reverse):
    from continuation import reserve, advance_reserved

    marks = LAB["LAB"]
    rig = marks["registration"](width, B, S)
    W, _, book, _, roster = marks["SCRIPT"]["instruments"](rig)
    loc = rig["loc"]
    assert loc(S) == 0 and loc(B) == rig["mesh"].bea
    assert W == LAB["W"]

    def grant(bank, homes):
        requests = [loc(u) for u in homes]
        child = reserve(bank, requests)
        advance_reserved(child, requests, reverse=reverse)
        assert child.settled and not child.remaining
        return child

    def reports(bank):
        return [bank.front[j, :int(bank.credit[i])].tolist()
                for j, i in ((1, loc(B)), (0, loc(S)))]

    cases = {}
    for key, source in (("0", 7), ("2", LAB["C"])):
        start, formation = rig["source_bank"]([source])
        bank = rig["fund"](start, [2]*3)
        opening = [formation, book(start, bank)]
        for size in (1, 1, 25):
            child = grant(bank, [W]*size)
            opening.append(book(bank, child))
            bank = child
        cases[key] = dict(opening=opening, reports=reports(bank))
        for mode, batches in (("forward", [[4], [12]]), ("reverse", [[12], [4]]),
                              ("joint", [[4, 12]])):
            here = bank
            words = []
            for homes in batches:
                child = grant(here, homes)
                words.append(book(here, child))
                here = child
            cases[key][mode] = dict(words=words, reports=reports(here))
    return dict(cases=cases, roster=roster, pair=[B, S])


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record once.")
    raw = LAB["PEER"]["encode"](capture(14, False))
    assert raw == LAB["PEER"]["encode"](capture(16, True))
    out = HERE / "books.json.gz"
    if "--record" in sys.argv and not out.exists():
        with out.open("xb") as file:
            file.write(compress(raw, mtime=0))
    assert decompress(out.read_bytes()) == raw
    print(len(raw), len(out.read_bytes()), sha256(raw).hexdigest())
