"""Reacquire prefixes from complete Level 3 settlements in both traversal orders."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from engine import VERSION, Settlement, prepare


def capture(seed, placement, reverse):
    a = prepare(level=3, seed=seed, stock=4, placement=placement, reverse_priority=reverse)
    bank = Settlement(a).advance()
    assert VERSION == "level_indexed_repair/0.1" and bank.settled
    second = Settlement(a).advance(reverse=True)
    assert second.settled and second.fingerprint() == bank.fingerprint()
    muted = prepare(level=3, seed=seed, stock=4, placement=placement,
                    reverse_priority=reverse, mute_fifth=True)
    silent = Settlement(muted).advance()
    assert silent.settled and muted.sources == a.sources
    assert (silent.start == bank.start).all()
    assert (silent.tape == (bank.tape & 127)).all()
    if (seed, placement, reverse) == (1477, 1, False):
        prior = json.loads((HERE.parents[1] / "third_direction/five-readings.json").read_bytes())
        assert a.sources == prior["sources"]
        count = sum(int(bank.credit[u]) for u in range(a.sink) if u not in a.sources)
        assert count == prior["readings"]["nonSourceReceipts"]
    books = {str(h): [a.near[h].tolist(), a.priority[h].tolist(), bank.words(h)[:270].tobytes().hex()]
             for h in range(a.sink) if a.active[h]}
    return [seed, placement, reverse, a.sources, bank.fingerprint(), books]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--capture"]):
        raise SystemExit("Enable assertions. Use --capture only for a new archive.")
    settings = [(1477, 1, False), (1477, 1, True), (31091, 1, False), (31091, 2, False)]
    data = [capture(*case) for case in settings]
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "books.json.gz"
    if sys.argv[1:] and not file.exists():
        with file.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(len(data), "complete settlements in two orders.", file.stat().st_size, sha256(raw).hexdigest())
