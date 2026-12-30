"""Let Bea buy the same running inquiry after every eligible common intake."""

import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LEX = run_path(str(HERE / "acquire.py"))


def collect():
    with gzip.open(HERE / "books.json.gz", "rt") as archive:
        roster = json.load(archive)
    output = []
    for panel in roster:
        origin, _ = LEX["OLD"]["commission"](False, panel["reverse"], None, True)
        eligible = set(map(int, panel["original"])) | set(map(int, panel["other"]))
        trials = {
            u: {
                mode: LEX["trial"](
                    origin, u, None, [11] * 20, park_after=mode == "parked"
                )
                for mode in ("retained", "parked")
            }
            for u in sorted(eligible)
        }
        # Local work with the same holding at Ada but no six-contact science release.
        fresh = LEX["trial"](origin, 0, None)
        output.append(dict(reverse=panel["reverse"], cases=trials, fresh=fresh))
    return output


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    raw = json.dumps(collect(), sort_keys=True, separators=(",", ":")).encode()
    p = HERE / "buyer.json.gz"
    if args.record:
        with p.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(p.read_bytes()) == raw
    print(
        "19 matching origins, both retention controls, both priorities and Bea's 20 questions verified."
    )
