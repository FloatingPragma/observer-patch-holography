"""Two remote purchases followed by the same launch, with ordinary and marked books."""

import argparse
from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "remote.py"))
S = R["S"]


def expose(start, a, z, reverse):
    amounts = Counter((a, z))
    cut, before, funds = S["spend"](start, amounts, reverse)
    assert funds == {str(u): n for u, n in amounts.items()}
    funding = [[u, int(start.credit[u]+start.debit[u]), n] for u, n in sorted(amounts.items())]
    end, trial = R["purchase"](cut, 10, 6, reverse)
    marks = [end.front[i, start.credit[u]:end.credit[u]].tolist() for i, u in enumerate((0, 5))]
    return dict(prior=dict(grants=funding, books=before), trial=trial, marks=marks)


def collect():
    original = json.loads(gzip.decompress((HERE / "range_pulses.json.gz").read_bytes()))
    source = json.loads(gzip.decompress((S["OLD"] / "books.json.gz").read_bytes()))["source"]
    stations = {int(u) for panel in original["panels"].values()
                for row in panel.values() for u in row["books"]}
    cases = {}
    seen = set()
    for bank, reverse in S["openings"]():
        post, row = R["purchase"](bank, 27, 1, reverse)
        assert row["books"] == source and not post.mask.any()
        assert post.a.bea == 5 and post.credit[[0, 5]].tolist() == [156, 161]
        # Supply two labels once on a separate copy. Nothing is changed during flight.
        marked = S["A"]["reserve"](post, {})
        marked.mask[19] = 1
        marked.mask[34] = 2
        for anchor in (21, 61):
            for z in sorted(stations):
                key = f"{anchor}/{z}"
                plain = expose(post, anchor, z, reverse)
                tagged = expose(marked, anchor, z, reverse)
                assert plain["marks"] == tagged["marks"]
                for name in ("prior", "trial"):
                    words = tagged[name]["books"]
                    seen.update(words)
                    assert plain[name]["books"] == {
                        k: bytes(op & 7 for op in bytes.fromhex(raw)).hex()
                        for k, raw in words.items()}
                    assert plain[name].keys() == tagged[name].keys()
                    for k in plain[name].keys() - {"books"}:
                        assert plain[name][k] == tagged[name][k]
                if reverse:
                    assert cases[key] == tagged
                else:
                    cases[key] = tagged
    assert reverse and len(cases) == 544 and cases["21/61"] == cases["61/21"]
    chart = {u: [post.near[int(u)].tolist(), post.priority[int(u)].tolist()] for u in seen}
    return dict(cases=cases, chart=chart, sink=post.a.sink)


def main(record):
    path = HERE / "peer.json.gz"
    data = collect()
    if record:
        with path.open("xb") as writer:
            text = json.dumps(data, sort_keys=True, separators=(",", ":"))
            writer.write(gzip.compress(text.encode(), mtime=0))
    assert json.loads(gzip.decompress(path.read_bytes())) == data
    print(sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    main(parser.parse_args().record)
