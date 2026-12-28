"""Archive pre-source calibration journals of the paid route's working homes and gates."""

from argparse import ArgumentParser
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
native = run_path(str(HERE / "acquire_mid.py"))["radial"]


def acquire():
    data = {}
    source_library = (
        native["CUT"].parent
        / "transverse_survey/reciprocal_beams/boundary_range/free_return/source_records.py"
    )
    archive = run_path(str(source_library))["source_archive"]
    for seed in (1499, 1500, 1501, 1502, 1503):
        sites = {int(h): r for h, r in archive(seed)["sites"].items()}
        bank = native["Settlement"](
            native["prepare"](202, seed=seed, stock=4, reverse_priority=True)
        ).advance()
        region, cut = list(native["rims"](sites, bank.a.sink))[8]
        homes = region | {v for u, v in cut}
        data[str(seed)] = {str(h): bank.words(h).tobytes().hex() for h in sorted(homes)}
        for h in homes:
            assert len(bank.words(h)) == bank.credit[h] + bank.debit[h]
            assert int(bank.credit[h]) == sites[h]["credit"]
    return data


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "cold-books.json.gz"
    if args.record:
        dest.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(
        "Cold payment calibrations reproduced on five openings before source admission."
    )
