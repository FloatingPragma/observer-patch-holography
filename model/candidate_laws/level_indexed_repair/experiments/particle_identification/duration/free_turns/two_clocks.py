"""Run every preliminary purchase and retain the complete three local releases per case."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "remote.py"))
S = R["S"]
purchase = R["purchase"]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def collect():
    original = load(HERE / "range_pulses.json.gz")
    pilot = load(HERE / "remote.json.gz")["cases"]
    source = load(S["OLD"] / "books.json.gz")["source"]
    stations = {int(u) for panel in original["panels"].values()
                for row in panel.values() for u in row["books"]}
    assert len(stations) == 272
    cases = {}
    seen = set()
    for bank, reverse in S["openings"]():
        post, row = purchase(bank, 27, 1, reverse)
        assert row["books"] == source
        for u in (10, 69):
            _, row = purchase(post, u, 6, reverse)
            assert row == original["panels"]["6"][str(u)]
        for z in sorted(stations):
            changed, prior = purchase(post, z, 1, reverse)
            one = purchase(changed, 10, 6, reverse)[1]
            two = purchase(changed, 69, 6, reverse)[1]
            if str(z) in pilot:
                assert prior == pilot[str(z)]["prior"]
                assert two == pilot[str(z)]["trials"]["69"]
            for row in (prior, one, two):
                seen.update(row["books"])
            case = {"prior": prior, "10": one, "69": two}
            if reverse:
                assert cases[str(z)] == case
            else:
                cases[str(z)] = case
    assert reverse and len(cases) == len(stations)
    chart = {u: [post.near[int(u)].tolist(), post.priority[int(u)].tolist()] for u in seen}
    return dict(cases=cases, chart=chart, sink=post.a.sink)


def main(record):
    path = HERE / "two_clocks.json.gz"
    data = collect()
    if record:
        with path.open("xb") as writer:
            text = json.dumps(data, sort_keys=True, separators=(",", ":"))
            writer.write(gzip.compress(text.encode(), mtime=0))
    assert load(path) == data
    print(sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    main(parser.parse_args().record)
