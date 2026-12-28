"""Two native message bits put the returned signal in the caller's own receipts."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
setup = runpy.run_path(str(HERE / "acquire.py"))
original, sphere, route = setup["original"], setup["sphere"], setup["ROUTE"]


def acquire():
    radar = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    previous = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    measurements = []
    for collar, case in radar.items():
        for panel in case["panels"]:
            guide, priority = panel["guide"], panel["priority"]
            ready, ids, _ = original["open_bank"](
                original["GUIDES"][guide], previous["reporters"], int(collar), priority
            )
            for trial in panel["trials"]:
                caller, dose = trial["caller"], trial["dose"]
                mirror = route[-1] if caller == route[0] else route[0]
                for admitted in (True, False):
                    # Use the five native message slots as laboratory markings.
                    # Only the enrolled caller and mirror receive opening marks.
                    mask = ready.a.mask.copy()
                    mask.fill(0)
                    mask[ids[caller]] = 1
                    mask[ids[mirror]] = 2 if admitted else 0
                    opening = sphere.Settlement(replace(ready.a, mask=mask)).advance()
                    grants = {ids[caller]: dose} if dose else {}
                    sample = sphere.reserve(opening, grants)
                    sphere.advance_reserved(sample, grants)
                    assert sample.settled and not sample.remaining
                    # Changing message content must preserve every contact and local event.
                    for node in route:
                        unmarked = bytes.fromhex(trial["books"][str(node)])
                        marked = sample.words(ids[node]).tobytes()
                        assert bytes(b % 8 for b in unmarked) == bytes(
                            b % 8 for b in marked
                        )
                    words = {
                        str(node): sample.words(ids[node]).tobytes().hex()
                        for node in route
                    }
                    measurements.append(
                        dict(
                            collar=int(collar),
                            guide=guide,
                            priority=priority,
                            caller=caller,
                            reflector=mirror,
                            dose=dose,
                            markedReflector=admitted,
                            books=words,
                        )
                    )
    return measurements


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    assert __debug__
    result = acquire()
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "marked-books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(f"Reproduced {len(result)} native marked and blank exposures.")
