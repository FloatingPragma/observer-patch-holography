"""Reacquire complete inside and outside journals on the two held openings."""
from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
AREA = HERE.parents[1]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def acquire():
    kit = run_path(str(AREA.parents[1] / "acquire.py"))
    prior = load(HERE.parent / "held" / "books.json.gz")
    donors = load(HERE.parent / "held" / "sources.json.gz")
    geography = load(AREA.parents[1] / "books-202-1500.json.gz")
    sites = {int(h): v for h, v in geography["sites"].items()}
    measure = run_path(str(AREA.parents[1] / "shared" / "measure.py"))
    cuts = list(measure["rims"](sites, geography["sink"]))
    cohort = {str(h) for k in (3, 4, 5) for pair in cuts[k][1] for h in pair}
    output = {}
    for seed in (1507, 1508):
        base = kit["Settlement"](kit["prepare"](202, seed=seed, stock=4, reverse_priority=True)).advance()
        arms = {}
        for mask in range(8):
            optional = [h for j, h in enumerate((9, 4, 6)) if mask & (1 << j)]
            for donor in (0, 3):
                s = kit["settle"](base, [donor, *optional])
                assert (s.stock[s.a.active] == 1).all()
                book = kit["paid_words"](base, s)
                key = f"{mask}/{donor}"
                assert {h: w for h, w in book.items() if h in cohort} == prior[str(seed)][key]
                assert {h: book.get(h, "") for h in ("0", "3")} == donors[str(seed)]["arms"][key]
                arms[key] = book
        output[str(seed)] = {"arms": arms}
    return output


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions.")
    path = HERE / "books.json.gz"
    data = acquire()
    if args.record:
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert data == load(path)
    print("Verified 32 held full journals against the earlier boundary and donor captures.")
