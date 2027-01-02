"""Independent copies with two admissions, plus one selected triple."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from engine import Settlement, prepare  # noqa: E402
from continuation import reserve, advance_reserved  # noqa: E402

WORKERS = range(38)


def trial(parent, cuts, grant, reverse):
    child = reserve(parent, grant)
    advance_reserved(child, grant, limit=0)
    assert child.funding_log == {(u, cuts[u]): (1,) for u in grant}
    visits = []
    fields = sha256()
    while not child.settled:
        assert len(visits) < 10000
        assert child.progress[0] % 2 == len(visits) % 2
        # Snapshot before every service, including empty responses.
        for a in (child.known, child.page):
            fields.update(a[:38].astype("<i8", copy=False).tobytes())
        before = child.debit[:38].copy()
        child.advance(limit=1, reverse=reverse)
        visits.append(
            [
                u
                for u, n in enumerate((child.debit[:38] - before).tolist())
                for _ in range(n)
            ]
        )
    words = [child.words(i)[cuts[i] :].tobytes().hex() for i in WORKERS]
    return [visits, words, fields.hexdigest()]


def capture():
    cold = Settlement(
        prepare(0, placement=1, seed=5007, stock=4, reverse_priority=False)
    ).advance()
    assert cold.settled and cold.a.bea == 11 and cold.progress[0] % 2 == 0
    cuts = list(map(int, (cold.credit + cold.debit)[:38]))
    raw = [cold.words(i).tobytes().hex() for i in WORKERS]
    result = []
    for grant in [*combinations(WORKERS, 2), (3, 4, 6)]:
        sample = trial(cold, cuts, grant, False)
        assert trial(cold, cuts, grant, True) == sample
        result.append([grant, *sample])
    return [raw, cold.known[:38].tolist(), cold.page[:38].tolist(), result]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates an absent file only.")
    raw = json.dumps(capture(), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest(), flush=True)
    path = HERE / "pairs.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
