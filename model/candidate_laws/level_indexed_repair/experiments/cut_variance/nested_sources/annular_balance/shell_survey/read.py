"""Read the shell censuses from native paid journals."""
from argparse import ArgumentParser
from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ANNULUS = HERE.parent
CUT = ANNULUS.parents[1]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def flight(words, sites, sink, home):
    books = {int(h): bytes.fromhex(w) for h, w in words.items()}
    indices, receipts = Counter(), Counter()
    while home != sink:
        value = books[home][indices[home]]
        indices[home] += 1
        port = value & 7
        assert port < 3 and value >> 3 == 31
        peer = sites[home]["near"][port]
        if peer != sink:
            slot = sites[peer]["priority"].index(home)
            assert books[peer][indices[peer]] == (31 << 3) + 3 + slot
            indices[peer] += 1
            receipts[peer] += 1
        home = peer
    assert dict(indices) == {h: len(w) for h, w in books.items()}
    return receipts


def measure():
    captures = load(HERE / "books.json.gz")
    original = load(CUT / "books-202-1500.json.gz")
    sites = {int(h): v for h, v in original["sites"].items()}
    sink = original["sink"]
    rims = list(run_path(str(CUT / "nested_sources/read.py"))["rims"](sites, sink))
    bands = [rims[4][0] - rims[3][0], rims[5][0] - rims[4][0]]
    launches = sorted(set.union(*bands))
    assert len(launches) == 35 and not bands[0] & bands[1]
    source = load(ANNULUS / "books.json.gz")
    result = {"homesPerBand": list(map(len, bands)), "openings": {}}
    for opening, archive in captures.items():
        table, examples = {}, []
        for mask in range(8):
            totals = Counter()
            for h in launches:
                paired = {}
                for d in (0, 3):
                    words = archive["arms"][f"{mask}/{d}"][str(h)]
                    paired[d] = [flight(w, sites, sink, h) for w in words]
                for step in range(2):
                    for idx, band in enumerate(bands):
                        for observer in sorted(band):
                            a, b = (paired[d][step][observer] for d in (0, 3))
                            totals[step, idx, "homes"] += int(b > 0) - int(a > 0)
                            totals[step, idx, "receipts"] += b - a
                            if (a > 0) != (b > 0) and len(examples) < 3:
                                dates = []
                                for donor, count in ((0, a), (3, b)):
                                    prior = source[opening]["arms"][f"{mask}/{donor}"]
                                    prefix = bytes.fromhex(prior.get(str(observer), ""))
                                    before = archive["openingCredits"][str(observer)]
                                    before += sum((v & 7) >= 3 for v in prefix)
                                    if step:
                                        before += paired[donor][0][observer]
                                    dates.append([before + 1, before + count] if count else None)
                                examples.append(dict(mask=mask, launch=h, flight=step+1,
                                                     observer=observer, receiptRanges=dates))
            table[str(mask)] = {
                k: [[totals[step, i, k] for i in range(2)] for step in range(2)]
                for k in ("homes", "receipts")
            }
        result["openings"][opening] = dict(backgrounds=table, examples=examples)
    # Certificate input: first visits and repeat visits form disjoint readings.
    selected = result["openings"]["1500"]["backgrounds"]
    for mask, expected in (("5", (-15, -16, -15, -24)), ("7", (-11, -11, -9, -12))):
        row = selected[mask]
        assert row["homes"][0] == row["receipts"][0] == [0, 0]
        inner, outer = row["homes"][1]
        total_in, total_out = row["receipts"][1]
        assert (inner, total_in-inner, outer, total_out-outer) == expected
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    data = json.dumps(measure(), sort_keys=True, indent=2) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(data)
    assert path.read_text() == data
    print("Verified the two shell censuses across 2,240 native probe flights.")
