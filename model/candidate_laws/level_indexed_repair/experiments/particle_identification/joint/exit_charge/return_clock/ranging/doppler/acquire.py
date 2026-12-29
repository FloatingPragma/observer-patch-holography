"""Deliver one more mark after each paid second reply without changing the original bank."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parents[1] / "delay_bracket"
lab = run_path(str(PRIOR / "outer_acquire.py"))
sim = lab["S"]


def sample(width):
    rows = {}

    def close(key, original, ids, pilot, pay):
        if key.endswith("/0"):
            return
        # The pilot just received its second reply. Only this disposable copy
        # admits new funding. A full turn returns the pilot to its ready door.
        h = ids[pilot]
        assert original.credit[h] == 4
        trial = sim.reserve(original, {h: 3})
        sim.advance_reserved(trial, {h: 3}, limit=0)
        rows[key] = [pay(trial, pilot) for _ in range(3)]
        assert trial.hand[h] == original.hand[h] and trial.credit[h] == 4

    raw = lab["acquire"](width, roundtrips=True, after_trial=close)
    assert raw == gzip.decompress((PRIOR / "roundtrips.json.gz").read_bytes())
    assert len(rows) == 8
    return json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    payload = sample(3)
    assert sample(6) == payload
    target = HERE / "closing.json.gz"
    if args.record:
        target.write_bytes(gzip.compress(payload, mtime=0))
    assert gzip.decompress(target.read_bytes()) == payload
    print("Eight terminal turns and all sixteen original arms agree on both collars.")
