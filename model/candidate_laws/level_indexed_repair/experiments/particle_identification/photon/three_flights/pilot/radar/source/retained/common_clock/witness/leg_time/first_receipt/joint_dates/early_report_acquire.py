"""Acquire reciprocal reports ordered by local first/second and twelfth pilot receipts."""

import gzip
import json
import sys
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
REPORT = run_path(str(HERE / "mark_report_acquire.py"))


def acquire(first, width):
    model = run_path(str(first / "acquire.py"))
    service = model["S"]
    phase = service["S"]["read"]["load"](first.parents[1] / "phase.json.gz")
    early, twin = {}, {}
    for short, bank, loc, *_ in model["A"]["openings"](width, -1):
        key = "-1/" + short
        if key not in REPORT["KEYS"]:
            continue
        early[key], twin[key] = {}, {}
        path = service["S"]["read"]["free_path"](phase[key]["bare"], 1950)
        for ink in (0, 3):
            ready, pilots = service["arrange"](bank, loc, path, "normal", ink)
            for live in (0, 1):
                twin[key][f"{ink}/{live}"] = REPORT["report"](
                    service, ready, loc, pilots, 417, 12, 12, "independent", live
                )
                for call in (1, 2):
                    for mode in ("one", "reply"):
                        case = REPORT["report"](
                            service, ready, loc, pilots, 417, call, 12, mode, live
                        )
                        early[key][f"{ink}/{live}/{call}/12/417/{mode}"] = case
    assert set(early) == set(twin) == set(REPORT["KEYS"])
    return {"early_reports": early, "twin_reports": twin}


if __name__ == "__main__":
    record = "--record" in sys.argv
    args = [item for item in sys.argv[1:] if item != "--record"]
    if not __debug__ or len(args) > 1:
        raise SystemExit("Use assertions and optionally the first_receipt directory.")
    first = Path(args[0]).resolve() if args else HERE.parent
    data = acquire(first, 3)
    assert data == acquire(first, 4)
    for name, archive in data.items():
        raw = json.dumps(archive, sort_keys=True, separators=(",", ":")).encode()
        stored = HERE / (name + ".json.gz")
        if record:
            with stored.open("xb") as stream:
                stream.write(gzip.compress(raw, mtime=0))
        assert raw == gzip.decompress(stored.read_bytes())
    print("40 early and independent paired exposures reproduced at both collars.")
