"""Acquire the frozen one-grant scans and all later purchases at both priorities."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from continuation import advance_reserved, reserve  # noqa: E402
from engine import Settlement, prepare  # noqa: E402

PLAN = run_path(str(HERE / "scan.py"))


def trial(parent, prefix, bid, reverse, *, donors=None, block=PLAN["SCAN"]):
    """Archive every new compact entry, the next lane and 38 scan deltas."""
    if donors is None:
        donors = (13,) * bid
    else:
        assert not bid
    grants = (*prefix, *block, *donors, 18)
    child = reserve(parent, grants)
    cuts = list(map(int, (parent.debit + parent.credit)[:38]))
    records = []
    for j, source in enumerate(grants):
        if j == len(prefix):
            initial = child.credit[:38].copy()
        advance_reserved(child, [source], reverse=reverse)
        assert child.settled and child.stock[:38].tolist() == [1] * 38
        assert child.stock[child.a.sink] == parent.stock[parent.a.sink] + j + 1
        assert child.remaining.total() == len(grants) - j - 1
        if j + 1 == len(prefix) + len(block):
            deltas = (child.credit[:38] - initial).tolist()
        books = {}
        for u, cut in enumerate(cuts):
            word = child.words(u)[cut:].tobytes()
            if word:
                books[str(u)] = word.hex()
                cuts[u] += len(word)
        records.append([int(child.progress[0] % 2), books])
    return [deltas, records]


def capture():
    panels = []
    failed = []
    for flipped in (False, True):
        bank = Settlement(
            prepare(0, placement=1, seed=5007, stock=4, reverse_priority=flipped)
        ).advance()
        assert bank.settled and bank.stock[:38].tolist() == [1] * 38
        rows = []
        for prefix, bid in PLAN["programs"]():
            samples = []
            for reverse in (False, True):
                try:
                    samples.append(trial(bank, prefix, bid, reverse))
                except Exception as error:
                    samples.append(
                        {"failure": type(error).__name__, "detail": str(error)}
                    )
            if samples[0] != samples[1] or isinstance(samples[0], dict):
                failed.append((flipped, prefix, bid))
                record = {"traversals": samples}
            else:
                record = samples[0]
            rows.append([prefix, bid, record])
        panels.append(rows)
    return json.dumps(panels, separators=(",", ":")).encode(), failed


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record only creates an absent archive.")
    raw, failed = capture()
    path = HERE / "scan.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as output:
            output.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print("Uncompressed SHA-256", sha256(raw).hexdigest())
    assert not failed, failed
    print("Both traversal orders match in both priority panels.")
