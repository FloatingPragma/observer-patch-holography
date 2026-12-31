"""Price two closed paths and calibrate immediate passages on the same settled account."""

from pathlib import Path
from runpy import run_path
import argparse
import gzip
from hashlib import sha256
import json

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "source_race.py"))


def collect():
    original = json.loads(gzip.decompress((S["OLD"] / "books.json.gz").read_bytes()))
    data = {}
    for bank, reverse in S["openings"]():
        post, flight, grants = S["spend"](bank, {27: 1}, reverse)
        assert flight == original["source"] and grants == {"27": 1} and post.settled
        for n in (6, 12, 97):
            panel = {}
            sites = (5, 46) if n == 97 else (12, 5, 0, 3, 10, 25, 27, 44, 69, 96, 71, 46)
            for u in sites:
                cut = int(post.credit[u]+post.debit[u])
                end, books, amounts = S["spend"](post, {u: n}, reverse)
                assert end.settled and amounts == {str(u): n}
                assert end.funding_log[u, cut][-1] == n
                packet = dict(purchase=[u, cut, n], books=books)
                if n != 97 and str(u) in original["prices"][str(n)]:
                    assert packet == original["prices"][str(n)][str(u)]
                panel[str(u)] = packet
            assert data.setdefault(str(n), panel) == panel
    homes = {int(k) for panel in data.values() for case in panel.values() for k in case["books"]}
    chart = {str(u): [post.near[u].tolist(), post.priority[u].tolist()] for u in homes}
    return dict(panels=data, chart=chart, sink=post.a.sink)


def main(record):
    path = HERE / "range_pulses.json.gz"
    data = collect()
    if record:
        with path.open("xb") as f:
            raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
            f.write(gzip.compress(raw, mtime=0))
    assert json.loads(gzip.decompress(path.read_bytes())) == data
    print(sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    main(parser.parse_args().record)
