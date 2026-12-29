"""Reacquire only fresh endpoint journals for the two held openings."""
from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def acquire(annulus):
    lab = annulus.parent.parent
    reader = run_path(str(lab / "shared" / "measure.py"))
    ref = json.loads(gzip.decompress((lab / "books-202-1500.json.gz").read_bytes()))
    sites = {int(h): data for h, data in ref["sites"].items()}
    cuts = list(reader["rims"](sites, ref["sink"]))
    homes = sorted({h for depth in (3,4,5) for door in cuts[depth][1] for h in door})
    kit = run_path(str(lab / "acquire.py"))
    record = {}
    for seed in (1507,1508):
        bank = kit["Settlement"](kit["prepare"](202, seed=seed, stock=4, reverse_priority=True)).advance()
        assert int(bank.a.sink) == ref["sink"]
        for h in sites:
            assert bank.near[h].tolist() == sites[h]["near"]
            assert bank.priority[h].tolist() == sites[h]["priority"]
        old = bank.credit + bank.debit
        arms = {}
        for mask in range(8):
            bystanders = [h for bit,h in enumerate((9,4,6)) if mask & (1 << bit)]
            for donor in (0,3):
                grants = [donor,*bystanders]
                run = kit["settle"](bank, grants)
                # A completed clearing returns every working stock to one.
                # Check that the endpoint nets identify precisely the fresh grants.
                delta = (run.debit-bank.debit) - (run.credit-bank.credit)
                observed = {h:int(delta[h]) for h in sites if delta[h]}
                assert observed == dict.fromkeys(grants,1)
                new = run.credit + run.debit
                arms[f"{mask}/{donor}"] = {
                    str(h):run.words(h)[old[h]:new[h]].tobytes().hex()
                    for h in homes if old[h] != new[h]}
        record[str(seed)] = arms
    return json.dumps(record, separators=(",",":"), sort_keys=True).encode()


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("annular_balance", nargs="?", type=Path, default=HERE.parents[1])
    parser.add_argument("--record",action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    data = acquire(args.annular_balance.resolve())
    archive = HERE / "books.json.gz"
    if args.record:
        archive.write_bytes(gzip.compress(data,mtime=0))
    assert gzip.decompress(archive.read_bytes()) == data
    print("Verified the fresh endpoint books for 32 held native clearings.")
