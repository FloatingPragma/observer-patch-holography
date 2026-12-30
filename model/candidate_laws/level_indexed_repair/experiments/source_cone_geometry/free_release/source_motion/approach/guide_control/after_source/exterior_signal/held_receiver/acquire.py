"""Test the sealed forecast on the third receiver's own motor clock."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
RIG = run_path(str(HERE.parent / "acquire.py"))


def capture(width, survey=False):
    return RIG["capture"](
        width,
        survey=survey,
        receiver_suffix=788054,
        emitter_suffixes=(8, 97, 15),
        clock_path=(788148, 788151, 788144, 788049, 788054),
        allow_censored=True,
    )


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record", "--survey"}:
        raise SystemExit("Enable assertions.")
    survey = "--survey" in sys.argv
    data = {str(w): capture(w, survey) for w in (14, 18)}
    if survey:
        old = RIG["BASE"]["load"](HERE / "books.json.gz")
        reduced = {}
        for w, box in data.items():
            readings = {}
            for arm, t in box["trials"]["ring"]["trials"].items():
                for key, row in t["books"].items():
                    tab = row.pop("survey")
                    if tab:
                        readings[f"{arm}/{key}"] = tab
            assert json.loads(json.dumps(box["trials"])) == old[w]["trials"]
            reduced[w] = dict(roster=box["roster"], readings=readings)
        data = reduced
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / ("capture-surveys.json.gz" if survey else "books.json.gz")
    if "--record" in sys.argv:
        with target.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(target.read_bytes())
    print("The third receiver reproduces on both native collars.")
