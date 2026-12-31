"""Sample the two pages and peer marks held by 44 at the two intake cuts."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE / "clock_pages.py"))


def profiles():
    pair = json.loads(gzip.decompress((HERE / "peer.json.gz").read_bytes()))
    single = json.loads(gzip.decompress((HERE / "two_clocks.json.gz").read_bytes()))
    for key, row in pair["cases"].items():
        yield key, row["prior"], row["trial"]
    for z, row in single["cases"].items():
        for k in ("10", "69"):
            yield f"{z}+{k}", row["prior"], row[k]


def marked_copy(post):
    trial = W["A"]["reserve"](post, {})
    trial.mask[5], trial.mask[0], trial.mask[14] = 1, 2, 4
    return trial


def observe(start, prior, trial, reverse):
    reads, reports = [], []

    def sample(b, pos):
        reports.append([int(b.credit[44]), int(len(b.words(44)) - pos - 1),
                        b.known[44].tolist(), b.page[44, :2].tolist()])

    bank, _ = W["release"](start, prior, reverse, reads, sample)
    W["release"](bank, trial, reverse, reads, sample)
    return reports


def collect():
    source = json.loads(gzip.decompress((W["S"]["OLD"] / "books.json.gz").read_bytes()))["source"]
    cases = {}
    for bank, reverse in W["S"]["openings"]():
        post, row = W["R"]["purchase"](bank, 27, 1, reverse)
        assert row["books"] == source and not post.mask.any() and not post.page.any()
        assert post.credit[[0, 5, 44]].tolist() == [156, 161, 73]
        tagged = marked_copy(post)
        for key, prior, trial in profiles():
            ordinary = observe(post, prior, trial, reverse)
            marked = observe(tagged, prior, trial, reverse)
            assert all(x[:3] == y[:3] and x[3] == [0, 0]
                       for x, y in zip(ordinary, marked, strict=True))
            if reverse:
                assert cases[key] == marked
            else:
                cases[key] = marked
    assert reverse and len(cases) == 1088
    return cases


def main(record):
    path = HERE / "positive.json.gz"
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
