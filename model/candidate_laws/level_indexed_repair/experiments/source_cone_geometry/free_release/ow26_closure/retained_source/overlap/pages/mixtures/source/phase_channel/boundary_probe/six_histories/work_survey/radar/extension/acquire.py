"""Continue each existing passive source train to 192 consecutive clearances."""

import gzip
import json
import sys
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RADAR = run_path(str(HERE.parent / "acquire.py"))
load = RADAR["load"]
STOP = 192


def capture(width):
    original = load(HERE.parent / "books.json.gz")[str(width)]
    work = load(HERE.parents[1] / "books.json.gz")[str(width)]
    stations = original["landmarks"]
    rows, settings = {}, {}

    def visit(rig, cut, first, second, record):
        name = f"{first}/{second}"
        if name not in original["settings"]:
            return
        initial = original["rows"][original["settings"][name]]
        old = work["cases"][name]["ordinary"]
        give, loc = rig["give"], rig["loc"]
        start = give(cut, [h for h in old["funded"] for _ in range(16)])
        assert record(cut, start)[str(stations[-1])] == old["to_z"] == initial["report"]
        assert [int(start.credit[loc(v)]) for v in stations] == initial["start"]
        drivers = []
        for source, first_shots in zip(stations, initial["drivers"], strict=True):
            continued = []
            bank = start
            assert len(first_shots) == 24
            for n in range(STOP):
                end = give(bank, [source])
                assert end.settled and not end.remaining
                shot = {
                    "words": record(bank, end),
                    "clocks": [int(end.credit[loc(v)]) for v in stations],
                }
                if n < len(first_shots):
                    assert shot == first_shots[n]["query"]
                else:
                    continued.append(shot)
                bank = end
            drivers.append(continued)
        key = next((k for k, other in rows.items() if other == drivers), name)
        rows[key] = drivers
        settings[name] = key

    setup = RADAR["PREP"]["capture"](width, on_report=visit)
    assert set(settings) == set(original["settings"])
    return {"roster": setup["roster"], "rows": rows, "settings": settings}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(
        {w: capture(w) for w in (3, 5)}, sort_keys=True, separators=(",", ":")
    ).encode()
    file = HERE / "books.json.gz"
    if sys.argv[1:]:
        with file.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print("All twelve preparations reproduced the first 24 launches and the next 168.")
