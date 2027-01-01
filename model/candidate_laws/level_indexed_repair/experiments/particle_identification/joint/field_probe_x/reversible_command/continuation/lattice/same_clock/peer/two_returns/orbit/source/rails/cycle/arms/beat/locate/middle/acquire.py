"""Native P,H and P,M registrations on separate copies of the same release."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "acquire.py"))
A = OLD["A"]


def trial(app, ids, cut, supplies, reverse):
    p, h = ids[:2]
    bank = A["Settlement"](app)
    bank.advance(limit=2 * cut, reverse=reverse)
    assert bank.debit[h] == 3 * cut
    for u, v in ((p, h), (h, p)):
        assert (
            bank.words(u).tolist().count(3 + app.priority[u].tolist().index(v)) == cut
        )
    dose = {ids[i]: n for i, n in zip((6, 7, 10), supplies, strict=True) if n}
    if dose:
        bank = A["reserve"](bank, dose)
        A["advance_reserved"](bank, dose, limit=0)
    bank.advance(reverse=reverse)
    assert bank.settled and bank.stock[app.sink] == 2048 + sum(supplies)
    assert (bank.stock[ids] == 1).all() and not bank.page.any()
    words = [bank.words(u).tobytes().hex() for u in ids]
    reports = [
        bank.front[i, : bank.credit[u]].tolist() for i, u in enumerate((p, app.bea))
    ]
    return words, reports


def compact(lab):
    app = OLD["opening"](lab)
    ids = lab["ids"]
    slot = 3 + lab["priority"][0].index(ids[1])
    tests = [(64, v) for v in product(range(4), repeat=3) if sum(v) <= 3]
    tests.extend((65 + lab["side"], v) for v in ((1, 0, 1), (0, 3, 0)))
    records = {}
    for cut, doses in tests:
        dates = []
        strips = []
        originals = None
        for target in (1, 7):
            a = replace(app, bea=ids[target])
            words, marks = trial(a, ids, cut, doses, False)
            assert (words, marks) == trial(a, ids, cut, doses, True)
            if originals is None:
                originals = words
            assert words == originals
            dates.append(marks)
            incoming = [v for v in bytes.fromhex(words[0]) if v >= 3]
            direct = [v for e, v in zip(incoming, marks[0], strict=True) if e == slot]
            strips.append(direct[64:85])
        raw = json.dumps([originals, *dates], separators=(",", ":")).encode()
        records[f"{cut}/" + "".join(map(str, doses))] = [
            *strips,
            sha256(raw).hexdigest(),
        ]
    return records


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing file.")
    labs = json.loads(decompress((HERE.parents[1] / "free.json.gz").read_bytes()))
    data = []
    for lab in labs:
        data.append(compact(lab))
        print(
            lab["level"],
            lab["side"],
            lab["extension"],
            lab["reverse_priority"],
            flush=True,
        )
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "dates.json.gz"
    if sys.argv[1:]:
        with out.open("xb") as file:
            file.write(compress(raw, mtime=0))
    assert decompress(out.read_bytes()) == raw
    print(sha256(raw).hexdigest(), flush=True)
