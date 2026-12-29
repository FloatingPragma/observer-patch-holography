"""Apply the two external boundary drives at two measured cuts of one ordinary flight."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
RETURNS = run_path(str(HERE.parents[1] / "acquire.py"))
DRIVE = run_path(str(HERE.parent / "acquire.py"))
CORE, WORK, RECORD = (RETURNS[k] for k in ("CORE", "WORK", "READER"))
SCALE, WATCH = DRIVE["SCALE"], DRIVE["WATCH"]
CENTER = 3048


def fork(bank, sites, deposits):
    # The unused capacity preserves the original prefix after the removal,
    # without treating the surplus as future available funding.
    child = CORE.reserve(bank, deposits + Counter({CENTER: 1}))
    assert np.all(child.stock == bank.stock) and child.stock[CENTER] == 2
    child.stock[CENTER] -= 1
    child.stock[child.a.sink] += 1
    assert np.all(child.stock[sites] == 1)
    for u in sites:
        assert np.array_equal(child.words(u), bank.words(u))
    CORE.advance_reserved(child, deposits)
    assert child.settled and child.remaining == {CENTER: 1}
    assert np.all(child.stock[sites] == 1)
    assert child.stock[child.a.sink] - bank.stock[bank.a.sink] == 1 + deposits.total()
    counts, observed = [], {}
    for u in sites:
        start = int(bank.credit[u] + bank.debit[u])
        words = child.words(u)[start:]
        tally = np.bincount(words & 7, minlength=6).tolist()
        assert tally[:3] == (child.sent[u] - bank.sent[u]).tolist()
        assert sum(tally[3:]) == child.credit[u] - bank.credit[u]
        counts.append(tally)
        if u in WATCH:
            observed[str(u)] = dict(words=words.tobytes().hex(), debit=int(child.debit[u]),
                                    credit=int(child.credit[u]))
    return dict(counts=counts, watched=observed, closingHand=child.hand[sites].tolist(),
                sink=int(child.stock[-1]))


def acquire():
    entry = RECORD["load"](RECORD["UN"] / "seeds202.json.gz")["1480"]
    op = WORK["prepare"](202, seed=1480)
    name = [str(2 * h + lane) for h in op.names for lane in (0, 1)]
    ids = {s: u for u, s in enumerate(name)}
    sites = np.flatnonzero(op.active).tolist()
    outlets = [(u, k) for u in sites for k, v in enumerate(op.near[u]) if v == op.sink]
    masks = DRIVE["METERS"]["masks"](outlets)
    panels = dict(zip(("alternating", "first-half"), masks, strict=True))
    bank = WORK["Settlement"](op)
    bank.advance(limit=entry["firstCut"])
    data = dict(level=202, placement=1, seed=1480, scale=SCALE, sites=sites,
                openingHand=op.hand[sites].tolist(), addresses={u: name[u] for u in WATCH},
                cuts={})
    for j, ticket in enumerate(entry["lastWalk"]):
        source = ids[ticket[0]]
        if j in (247, 251):
            assert bank.credit[CENTER] == {247: 769, 251: 771}[j]
            assert source == CENTER and np.flatnonzero(bank.stock[:-1] > 1).tolist() == [CENTER]
            prefix = {
                "watched": {u: dict(words=bank.words(u).tobytes().hex(),
                                    debit=int(bank.debit[u]), credit=int(bank.credit[u]))
                            for u in WATCH},
                "counts": [np.bincount(bank.words(u) & 7, minlength=6).tolist() for u in sites],
                "hand": bank.hand[sites].tolist(), "sink": int(bank.stock[-1]),
            }
            rows = {}
            for arm, doors in panels.items():
                deposits = Counter({u: SCALE * n for u, n in Counter(u for u, _ in doors).items()})
                rows[arm] = fork(bank, sites, deposits)
                print(j, arm, "drive issued", sum(sum(t[:3]) for t in rows[arm]["counts"]),
                      flush=True)
            data["cuts"][j] = dict(prefix=prefix, arms=rows)
            if j == 251:
                break
        before = int(bank.debit[source])
        while bank.debit[source] == before:
            bank.advance(limit=1)
        v = ids[ticket[1]]
        assert [name[source], name[v], int(bank.words(source)[-1]), int(bank.words(v)[-1]),
                int(bank.debit[source]), int(bank.credit[v])] == ticket
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
