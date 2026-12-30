"""Add the emitter to the survey at the cut of the native science ticket."""

import gzip
import json
import sys
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
MOUNT = run_path(str(HERE.parent / "acquire.py"))
load = MOUNT["BASE"]["load"]


def acquire():
    additions = {}
    for index, (book, survey) in enumerate(
        (("books", "survey"), ("second", "second-survey"))
    ):
        prior = load(HERE.parent / (book + ".json.gz"))
        old = load(HERE.parent / (survey + ".json.gz"))
        for width in (14, 18):
            w = str(width)
            new = MOUNT["capture"](width, bool(index), True, include_emitter=True)
            registered = json.loads(json.dumps(new["roster"]))
            previous = old[w]["roster"]
            assert all(registered.get(h) == r for h, r in previous.items()), (
                len(registered),
                len(previous),
                list(registered)[:3],
                list(previous)[:3],
            )
            rows = {}
            additions[book, w] = dict(
                rows=rows,
                roster={h: r for h, r in registered.items() if h not in previous},
            )
            for arm, trial in new["trials"]["ring"]["trials"].items():
                for handle, row in trial["books"].items():
                    measured = row.pop("survey")
                    if not measured:
                        continue
                    key = f"{arm}/{handle}"
                    before = old[w]["readings"][key]
                    *four, emitter = measured["members"]
                    assert four == before["members"] and emitter not in four
                    assert emitter == int(handle.split("/")[0])
                    for field in ("book", "prices", "fuel", "blank"):
                        assert json.loads(json.dumps(measured[field])) == before[field]
                    local = measured["local"]
                    for site, meter in before["local"].items():
                        assert local[site] == meter
                    extra = {
                        n: columns.pop(str(emitter))
                        for n, columns in measured["columns"].items()
                    }
                    assert measured["columns"] == before["columns"]
                    rows[key] = dict(
                        local={
                            s: m for s, m in local.items() if s not in before["local"]
                        },
                        emitter_columns=extra,
                    )
            assert json.loads(json.dumps(new["trials"])) == prior[w]["trials"]
            assert set(rows) == set(old[w]["readings"])
            print(book, width, len(rows), flush=True)
    return {"/".join(key): value for key, value in additions.items()}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions enabled, optionally with --record.")
    payload = json.dumps(acquire(), separators=(",", ":"), sort_keys=True).encode()
    dest = HERE / "emitter.json.gz"
    if sys.argv[1:]:
        with dest.open("xb") as f:
            f.write(gzip.compress(payload, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == payload
