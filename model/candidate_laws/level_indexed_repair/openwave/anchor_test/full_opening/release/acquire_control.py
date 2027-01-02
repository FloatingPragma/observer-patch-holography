"""Release once on 5007. Keep the two setup payments and all 38 local words."""

from collections import Counter
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3]))
from continuation import advance_reserved, reserve  # noqa: E402
from engine import Settlement, prepare  # noqa: E402


def trial(parent, bid, size, reverse):
    release = {0: size, 1: size}
    budget = Counter(release)
    budget.update([25, bid])
    bank = reserve(parent, budget)
    records = []
    for grant in ([25], [bid], release):
        cuts = (bank.credit[:38] + bank.debit[:38]).tolist()
        advance_reserved(bank, grant, reverse=reverse)
        assert bank.settled and bank.stock[:38].tolist() == [1] * 38
        records.append([bank.words(u)[j:].tobytes().hex() for u, j in enumerate(cuts)])
    assert not bank.remaining
    assert bank.stock[bank.a.sink] - parent.stock[parent.a.sink] == 2 + 2 * size
    journal = None
    if bid in (3, 14, 16):
        raw = json.dumps(list(bank.journal(35)), sort_keys=True, separators=(",", ":"))
        journal = sha256(raw.encode()).hexdigest()
    return [records, journal]


def acquire():
    rows = []
    errors = []
    for flip in (False, True):
        parents = [
            Settlement(
                prepare(0, placement=1, seed=5007, stock=4, reverse_priority=flip)
            ).advance(reverse=rev)
            for rev in (False, True)
        ]
        for bank in parents:
            assert bank.settled and bank.a.bea != 35
            assert [i for i, on in enumerate(bank.a.active) if on] == list(range(38))
        for bid in range(38):
            if bid in (21, 22, 32):
                continue  # Both sizes are already in books.json.gz.
            for size in (96, 102):
                samples = []
                for reverse, bank in enumerate(parents):
                    try:
                        samples.append(trial(bank, bid, size, bool(reverse)))
                    except Exception as exc:
                        samples.append(
                            {"failure": type(exc).__name__, "detail": str(exc)}
                        )
                if samples[0] != samples[1] or isinstance(samples[0], dict):
                    errors.append((flip, bid, size))
                    result = {"traversals": samples}
                else:
                    result = samples[0]
                rows.append([[flip, bid, size], result])
    return json.dumps(rows, separators=(",", ":")).encode(), errors


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record only creates an absent archive.")
    raw, failures = acquire()
    target = HERE / "control.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as output:
            output.write(compress(raw, mtime=0))
    assert raw == decompress(target.read_bytes())
    print("Decompressed SHA-256", sha256(raw).hexdigest())
    assert not failures, failures
