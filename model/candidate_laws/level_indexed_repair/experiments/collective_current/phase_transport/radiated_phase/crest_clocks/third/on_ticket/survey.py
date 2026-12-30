"""Acquire labelled and untouched copies, then make independent work purchases."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
native_trial = run_path(str(HERE / "acquire.py"))["native_trial"]


def survey(bank, ix, roster, reverse, wait):
    from continuation import reserve, advance_reserved

    cuts = {}
    trials = {"zero": {}}
    if wait == "period":
        for u in (64157, 62751, 62737, 62742):
            for amount in (48, 96):
                trials[f"{u}/{amount}"] = {ix[u]: amount}
    for key, grants in trials.items():
        b = reserve(bank, grants)
        advance_reserved(b, grants, reverse=bool(reverse))
        assert b.settled
        cuts[key] = {u: b.words(ix[u]).tobytes().hex() for u in roster}
    return cuts


def run():
    data = {}
    for rev in (0, 1):
        for gap in (2, 4):
            for arm in ("three", "first_two", "blank"):
                for wait in ("plain", "prompt", "period"):
                    data[f"{rev}/{gap}/{arm}/{wait}"] = native_trial(
                        ("three", gap, 1, 52, rev, "last", arm),
                        wait,
                        survey=survey,
                        blind=True,
                    )
            print(rev, gap, flush=True)
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates missing books.")
    payload = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "survey.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(payload, mtime=0))
    assert payload == gzip.decompress(path.read_bytes())
