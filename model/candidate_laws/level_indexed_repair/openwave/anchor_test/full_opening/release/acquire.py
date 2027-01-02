"""Ordinary one-batch releases, then separate interventions on W's local clock."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3]))
from continuation import reserve, advance_reserved  # noqa: E402
from engine import Settlement, prepare  # noqa: E402

PROTOCOL = run_path(str(HERE / "read.py"))


def trial(parent, bid, pair, tick, extra, reverse):
    grants = {j: v for j, v in enumerate(pair) if v}
    full = dict(grants)
    full.update({25: 1, bid: 1, 18: 1, 35: extra})
    bank = reserve(parent, full)

    def cut():
        return (bank.credit[:38] + bank.debit[:38]).tolist()

    def page(before):
        return [bank.words(u)[b:].tobytes().hex() for u, b in enumerate(before)]

    before = cut()
    for donor in (25, bid):
        advance_reserved(bank, [donor], reverse=reverse)
        assert bank.settled
    start = cut()
    opening = page(before)
    clock = int(bank.credit[35])
    if extra:
        advance_reserved(bank, grants, limit=0)
        while bank.credit[35] < clock + tick:
            assert not bank.settled
            advance_reserved(bank, limit=1, reverse=reverse)
        assert bank.credit[35] == clock + tick
        pulse = cut()[35] - start[35]
        advance_reserved(bank, {35: extra}, reverse=reverse)
    else:
        pulse = None
        advance_reserved(bank, grants, reverse=reverse)
    assert bank.settled and bank.remaining.total() == 1
    assert bank.stock[:38].tolist() == [1] * 38
    pages = page(start)
    stop = cut()
    advance_reserved(bank, [18], reverse=reverse)
    assert bank.settled and not bank.remaining
    assert bank.stock[:38].tolist() == [1] * 38
    assert bank.stock[parent.a.sink] - parent.stock[parent.a.sink] == sum(full.values())
    return [opening, pages, pulse, page(stop)]


def acquire():
    data = []
    failed = []
    for flip in (False, True):
        bank = Settlement(
            prepare(0, placement=1, seed=5007, stock=4, reverse_priority=flip)
        ).advance()
        panel = []
        for job in PROTOCOL["cases"]():
            samples = []
            for rev in (False, True):
                try:
                    samples.append(trial(bank, *job, rev))
                except Exception as e:
                    samples.append({"failure": type(e).__name__, "detail": str(e)})
            if samples[0] != samples[1] or isinstance(samples[0], dict):
                failed.append((flip, job))
                result = {"traversals": samples}
            else:
                result = samples[0]
            panel.append([job, result])
        print("priority", flip, "programs", len(panel), "failures so far", len(failed))
        data.append(panel)
    return json.dumps(data, separators=(",", ":")).encode(), failed


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions. --record creates an absent archive.")
    raw, failed = acquire()
    target = HERE / "books.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as stream:
            stream.write(compress(raw, mtime=0))
    assert raw == decompress(target.read_bytes())
    print("Decompressed SHA-256", sha256(raw).hexdigest())
    assert not failed, failed
