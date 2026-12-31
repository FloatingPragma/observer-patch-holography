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


def acquire(revised):
    DESIGN["check"]()
    designs = list(DESIGN["designs"](6))
    counts = DESIGN["LONG"] if revised else DESIGN["LEVELS"]
    table = designs[2] if revised else designs[0]
    data = {}
    for level in DESIGN["LEVELS"]:
        _, readers, circuits, chart, sites = DESIGN["layout"](level)
        for reverse in (False, True):
            name = f"{level}/{int(reverse)}"
            group = data[name] = {}
            controls = tuple(map(str, range(7))) if revised else ("four",)
            for setting in (*controls, *DESIGN["LAB"]["SETTINGS"]):
                if setting == "four":
                    result = RUN(level, reverse, chart, sites, readers, circuits, "---")
                elif setting in controls:
                    result = RUN(level, reverse, chart, sites, readers, circuits, "---",
                                 table=designs[int(setting)], counts=counts)
                else:
                    result = RUN(level, reverse, chart, sites, readers, circuits, setting,
                                 table=table, counts=counts)
                if setting not in controls and setting != "---":
                    # Lossless storage. The blank contains each unaltered page.
                    blank = group["---"][1]
                    assert result[1].keys() == blank.keys()
                    result[1] = {u: tape for u, tape in result[1].items() if tape != blank[u]}
                group[setting] = result
            print(name, len(group), flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / ("transfer.json.gz" if revised else "six.json.gz")
    if "--record" in sys.argv and not file.exists():
        with file.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(file.name, sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record", "--transfer"}:
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    acquire("--transfer" in sys.argv)
