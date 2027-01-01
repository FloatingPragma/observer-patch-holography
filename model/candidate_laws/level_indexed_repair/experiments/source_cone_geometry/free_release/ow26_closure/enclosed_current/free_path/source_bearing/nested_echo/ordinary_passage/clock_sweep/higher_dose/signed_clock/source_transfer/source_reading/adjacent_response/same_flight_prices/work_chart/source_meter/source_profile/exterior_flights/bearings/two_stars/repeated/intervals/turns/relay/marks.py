"""Replace the purchase at 7 by an actual incoming transfer. Check what changes at 16."""
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
S, A = LAB["S"], LAB["A"]


def capture():
    data = {False: {}, True: {}}
    for mesh, reverse, label, src, pair in S["sources"]():
        rows = {}
        for u in (0, 3):
            bank = A["reserve"](src, {u: 1, 20: 1})
            cut = src.credit+src.debit
            A["advance_reserved"](bank, {u: 1}, limit=0, reverse=reverse)
            while len(bank.words(16)) < cut[16]+2:
                assert not bank.settled
                bank.advance(limit=1, reverse=reverse)
            local = LAB["local"](bank)
            assert len(bank.words(16)) == cut[16]+2
            bank.advance(reverse=reverse)
            assert bank.settled
            signal = S["P"]["suffix"](bank, cut)
            cut2 = bank.credit+bank.debit
            A["advance_reserved"](bank, {20: 1}, reverse=reverse)
            assert bank.settled and not bank.remaining
            final = S["P"]["suffix"](bank, cut2)
            assert final != pair["shots"][1]["books"]
            rows[str(u)] = {"signal": signal, "reference": final,
                            "credit18": int(bank.credit[18]), "reply": local}
            print(label, u, reverse, local["known"])
        data[reverse][label] = rows
    assert data[False] == data[True]
    return json.dumps(data[False], sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive.")
    raw = capture()
    path = HERE / "marks.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
