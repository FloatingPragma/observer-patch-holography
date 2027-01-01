"""Walk the actual eight releases. Fork independent surveys at three later receipts."""
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE/"acquire.py"))
A, T, P = S["A"], S["T"], S["P"]


def collect():
    prior = P["load"](HERE.parent/"books.json.gz")
    train = P["load"](HERE.parent/"repeated/books.json.gz")
    rows = {}

    def follow(source, name, rev):
        sequence = (7,20)*4
        bank = source
        cuts = {}
        for j, buyer in enumerate(sequence):
            bank = A["reserve"](bank,{buyer:1})
            start = bank.credit+bank.debit
            before = int(bank.credit[18])
            shot = train["pairs"][name]["train"]["shots"][j]
            assert shot["grant"] == [buyer,int(start[buyer]),1]
            A["advance_reserved"](bank,{buyer:1},limit=0,reverse=rev)
            if j in (1,6,7):
                while bank.credit[18] == before:
                    assert not bank.settled
                    bank.advance(limit=1,reverse=rev)
                assert bank.credit[18] == before+1 == {1:58,6:64,7:65}[j]
                cut = bank.credit+bank.debit
                sales = {str(h):S["survey"](bank,h,2880,rev) for h in S["HOMES"]}
                cuts[str(before+1)] = dict(prefix=P["suffix"](bank,start), sales=sales)
            bank.advance(reverse=rev)
            assert bank.settled and P["suffix"](bank,start) == shot["books"]
            assert int(bank.credit[18]) == shot["credit18"]
            if j in (1,6,7):
                cuts[str(before+1)]["blank"] = P["suffix"](bank,cut)
                print(name,rev,before+1,flush=True)
        assert rows.setdefault(name,cuts) == cuts
    assert T["acquire"](follow=follow) == prior
    return rows


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive once.")
    raw = json.dumps(collect(),sort_keys=True,separators=(",",":")).encode()
    path = HERE/"transfer.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw,mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
