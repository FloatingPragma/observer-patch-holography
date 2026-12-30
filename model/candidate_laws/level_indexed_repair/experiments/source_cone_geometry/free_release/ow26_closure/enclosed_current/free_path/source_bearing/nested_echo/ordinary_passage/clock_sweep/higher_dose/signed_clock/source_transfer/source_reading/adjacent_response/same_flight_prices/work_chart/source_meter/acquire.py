"""Buy each source and its subsequent free probe on one fork of the registered preparation."""
from dataclasses import replace
import gzip
import hashlib
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
METER = HERE.parents[1]
LAB = run_path(str(METER / "acquire.py"))
A, shot, weak = LAB["A"], LAB["shot"], LAB["weak"]


def capture():
    F = LAB["F"]
    calibration = F["calibration"]()[0]
    old = F["BASE"]["load_file"](METER.parents[1] / "books.json.gz")
    plan = json.loads((HERE/"forecast.json").read_text())
    mesh = A["prepare"](202,seed=1477)
    residents = np.zeros_like(mesh.stock)
    residents[list(A["layers"](mesh))] = 1
    initial = A["Settlement"](replace(mesh,stock=residents,mask=np.zeros_like(mesh.mask))).advance()
    reference = None
    for reverse in (False,True):
        panel = calibration["panels"]["97"]
        opened,source = shot(initial,5,97,reverse=reverse)
        assert source == panel["source"]
        continued = weak(opened,panel["trials"][F["WEAK"]],reverse)
        opening,base = shot(continued,0,1,reverse=reverse)
        assert base == old["books"]["97"]["flights"]["0"]
        source_books,probe_books,funding = {},{},{}
        for case in plan["cases"]:
            name,amount = case.split("/")
            n = int(amount)
            if n:
                u = int(name)
                bank,paid = shot(opening,u,n,reverse=reverse)
                cut = int(opening.credit[u]+opening.debit[u])
                assert bank.funding_log[u,cut][-1] == n
                entry = [u,n]
            else:
                assert name=="blank"
                bank,paid,entry = opening,{},[None,0]
            end,probe = shot(bank,12,1,reverse=reverse)
            assert end.funding_log[12,int(bank.credit[12]+bank.debit[12])][-1]==1
            raw = json.dumps([paid,probe],sort_keys=True,separators=(",",":")).encode()
            trial = hashlib.sha256(raw).hexdigest()[:16]
            assert trial not in funding
            source_books[trial],probe_books[trial],funding[trial] = paid,probe,entry
        result = {"source_books":source_books,"probe_books":probe_books,"funding":funding}
        if reverse:
            assert result == reference
        else:
            reference = result
    return reference


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([],["--record"]):
        raise SystemExit("Enable assertions. --record writes new books.")
    raw = json.dumps(capture(),sort_keys=True,separators=(",",":")).encode()
    path = HERE/"books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as book:
            book.write(gzip.compress(raw,mtime=0))
    assert gzip.decompress(path.read_bytes())==raw
    print("Reproduced 58 source and subsequent free-flight trials in both native service orders.")
