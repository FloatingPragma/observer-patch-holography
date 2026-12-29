"""Change one grant at a time on a bounded Level 202 opening using ordinary service."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = HERE.parents[1]
BACKGROUNDS = (9, 4, 6)


def acquire():
    kit = run_path(str(LAB / "acquire.py"))
    archived = json.loads(gzip.decompress((LAB / "books-202-1500.json.gz").read_bytes()))
    sites = archived["sites"]
    result = {}
    for seed in (1500, 1502):
        bank = kit["Settlement"](kit["prepare"](202, seed=seed, stock=4, reverse_priority=True)).advance()
        assert bank.a.sink == archived["sink"]
        for key, site in sites.items():
            home = int(key)
            assert site["near"] == bank.near[home].tolist()
            assert site["priority"] == bank.priority[home].tolist()
        arms = {}
        for mask in range(8):
            bystanders = [h for bit, h in enumerate(BACKGROUNDS) if mask & (1 << bit)]
            for donor in (0, 3):
                grants = [donor, *bystanders]
                run = kit["settle"](bank, grants)
                words = kit["paid_words"](bank, run)
                if seed == 1500 and mask == 7:
                    ref = archived["modes"]["location"]["runs"][str(2 + int(donor == 3))]
                    assert words == ref["words"]
                arms[f"{mask}/{donor}"] = words
        result[str(seed)] = {
            "arms": arms,
            "witnessOrigins": {
                str(h): [int(bank.credit[h]), int(bank.credit[h] + bank.debit[h])]
                for h in (37, 56)
            },
        }
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Verified 32 ordinary clearings and the two archived reference journals.")
