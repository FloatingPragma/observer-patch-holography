"""Acquire the same observables with two timing contacts outside each circuit."""
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
DESIGN = run_path(str(HERE / "design.py"))
RUN = run_path(str(HERE / "acquire.py"))["run"]


def acquire():
    DESIGN["check"]()
    data = {}
    for level in DESIGN["LEVELS"]:
        _, readers, circuits, chart, sites = DESIGN["layout"](level)
        for reverse in (False, True):
            name = f"{level}/{int(reverse)}"
            group = data[name] = {}
            for setting in ("four", *DESIGN["LAB"]["SETTINGS"]):
                if setting == "four":
                    result = RUN(level, reverse, chart, sites, readers, circuits, "---")
                else:
                    result = RUN(level, reverse, chart, sites, readers, circuits, setting,
                                 table=DESIGN["TABLE"], counts=DESIGN["LEVELS"])
                if setting not in ("four", "---"):
                    # Lossless storage. The blank contains each unaltered page.
                    blank = group["---"][1]
                    assert result[1].keys() == blank.keys()
                    result[1] = {u: tape for u, tape in result[1].items() if tape != blank[u]}
                group[setting] = result
            print(name, len(group), flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "six.json.gz"
    if sys.argv[1:] == ["--record"] and not file.exists():
        with file.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print("Six stripes and the earlier blank", sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    acquire()
