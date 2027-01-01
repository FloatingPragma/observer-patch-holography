"""Instrument the original return on separate copies and check 16's local information."""
from collections import Counter
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE.parents[1] / "acquire.py"))
A = S["A"]
PILOT = {9: 7, 35: 7, 18: 7}
LATE = dict.fromkeys((0, 7, 9, 16, 18, 29, 33, 35), 48)


def local(bank):
    return {
        "word": bank.words(16).tobytes().hex(),
        "credit": int(bank.credit[16]), "debit": int(bank.debit[16]),
        "stock": int(bank.stock[16]), "hand": int(bank.hand[16]),
        "sent": bank.sent[16].tolist(), "known": bank.known[16].tolist(),
        "labels": int(bank.mask[16]), "pages": bank.page[16].tolist(),
        "journal": sha256(json.dumps(list(bank.journal(16)), sort_keys=True).encode()).hexdigest()
    }


def measure(src, arm, reverse, amount=1):
    free = arm == "free"
    first = {7: 1} if free else PILOT
    extra = {7: amount} if arm == "pilot" else {}
    last = {} if free else LATE
    bank = A["reserve"](src, Counter(first)+Counter(extra)+Counter(last))
    cut = src.credit+src.debit
    def word(u):
        return bank.words(u)[cut[u]:].tolist()

    if not free:
        A["advance_reserved"](bank, first, limit=2, reverse=reverse)
        assert word(7) == [5] and not word(16)
    A["advance_reserved"](bank, first if free else extra, limit=1, reverse=reverse)
    assert word(16) == [3] and word(7).count(1) == 1
    inbound = bank.known[7].tolist()
    receipt = local(bank)
    A["advance_reserved"](bank, limit=1, reverse=reverse)
    assert len(word(16)) == 2
    reply = local(bank)
    if not free:
        assert word(7).count(5) == 2 and word(7)[-1] == 5
    triggers = {str(u): len(word(u)) for u in last}
    A["advance_reserved"](bank, last, reverse=reverse)
    assert bank.settled and not bank.remaining
    return {
        "marks_from_7": inbound, "receipt": receipt, "reply": reply,
        "words": S["P"]["suffix"](bank, cut), "later": triggers,
        "loss": int(bank.stock[src.a.sink]-src.stock[src.a.sink])
    }


def capture():
    outcomes = {False: {}, True: {}}
    for mesh, reverse, label, src, pair in S["sources"]():
        panel = {arm: measure(src, arm, reverse) for arm in ("free", "pilot", "control")}
        assert panel["free"]["words"] == pair["shots"][0]["books"]
        for key in ("receipt", "reply", "marks_from_7"):
            assert panel["free"][key] == panel["pilot"][key] == panel["control"][key]
        sites = sorted({int(k) for row in panel.values() for k in row["words"]})
        panel["opening"] = {str(u): [int(src.stock[u]), int(src.hand[u])] for u in sites}
        panel["roster"] = {str(u): [mesh.near[u].tolist(), mesh.priority[u].tolist()] for u in sites}
        panel["sink"] = int(mesh.sink)
        panel["at_cut"] = local(src)
        outcomes[reverse][label] = panel
        print(label, reverse, len(sites), panel["free"]["reply"]["known"], flush=True)
    assert outcomes[False] == outcomes[True]
    return json.dumps(outcomes[False], sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive.")
    raw = capture()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
