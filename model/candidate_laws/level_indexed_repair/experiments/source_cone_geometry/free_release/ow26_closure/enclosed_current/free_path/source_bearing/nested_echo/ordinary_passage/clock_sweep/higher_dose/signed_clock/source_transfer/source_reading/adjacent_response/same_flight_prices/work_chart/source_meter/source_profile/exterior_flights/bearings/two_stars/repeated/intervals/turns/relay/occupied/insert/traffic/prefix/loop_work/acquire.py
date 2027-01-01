"""Register 16 and 29, then buy work on separate copies at the same U52."""
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE.parent / "third_capture.py"))
BASE, LAB, step = (L[k] for k in ("BASE", "LAB", "step"))
T = run_path(str(HERE.parent / "third.py"))
SITES = (16, 7, 29, 33, 18, 35, 52)


def prepare(src, ids, rev, e, x, y):
    b, _, _ = LAB["prepare"](src, ids, rev, e, {52: 1, 54: 1}, 51)
    step(b, {52: x, 54: y}, limit=2, reverse=rev)
    assert b.credit[ids[16]] == 241+e and b.words(ids[16])[-1] == 5
    return b, {52: 1-x, 54: 1-y}


def buy(cut, rest, rev, blank):
    lab = {}
    for n, site in product((3, 6, 12), SITES):
        bank = LAB["A"]["reserve"](cut, {site: n})
        step(bank, {**rest, site: n}, reverse=rev)
        assert bank.settled and not bank.remaining
        lab[f"{n}/{site}"] = {
            str(u): bank.words(u)[int(cut.debit[u]+cut.credit[u]):].tobytes().hex()
            for u in SITES
        }
        assert np.all(bank.debit >= blank.debit)
    return lab


def capture():
    old = T["purchases"]()
    scans = {False: {}, True: {}}
    samples, terminal = {}, {}
    for native, tagged in zip(BASE["S"]["sources"](), BASE["peer_sources"](29), strict=True):
        a, rev, name, src, _ = native
        ids, order, label, peer = tagged
        assert (label, order) == (name, rev)
        if name not in old:
            continue
        BASE["same_books"](src, peer, ids)
        panel = {}
        for e, x, y in product((0, 1), repeat=3):
            key = f"{e}/{x}/{y}"
            cut, rest = prepare(src, range(a.sink+1), rev, e, x, y)
            twin, grants = prepare(peer, ids, rev, e, x, y)
            assert rest == grants
            blank = LAB["A"]["reserve"](cut, {})
            step(blank, rest, reverse=rev)
            step(twin, grants, reverse=rev)
            assert blank.settled and not blank.remaining
            BASE["same_books"](blank, twin, ids)
            assert BASE["S"]["P"]["suffix"](blank, src.credit+src.debit) == old[name][key]["words"]
            for attr in ("stock", "hand"):
                v = getattr(blank, attr).tolist()
                assert terminal.setdefault(attr, v) == v
            start = int(src.credit[29]+src.debit[29])
            entries = [t for t in twin.journal(29) if t["version"] > start
                       and t["kind"] == "credit" and t["peer"] == twin.a.address(0)]
            panel[key] = dict(start=start, receipts=entries[:73])
            if name == "3,3,0,0,0" and key == "1/1/0":
                sellers = buy(cut, rest, rev, blank)
                prefix = {str(u): int(cut.credit[u]+cut.debit[u]-src.credit[u]-src.debit[u])
                          for u in SITES}
                samples[rev] = dict(books=sellers, prefix=prefix)
        print(name, rev, flush=True)
        scans[rev][name] = panel
    assert scans[False] == scans[True] and set(scans[False]) == set(old)
    assert samples[False] == samples[True]
    # Only openings and counterfactual continuation data, never new clock dates.
    return json.dumps(dict(panels=scans[False], sample=samples[False], terminal=terminal),
                      sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates the archive once.")
    raw = capture()
    path = HERE / "payments.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
