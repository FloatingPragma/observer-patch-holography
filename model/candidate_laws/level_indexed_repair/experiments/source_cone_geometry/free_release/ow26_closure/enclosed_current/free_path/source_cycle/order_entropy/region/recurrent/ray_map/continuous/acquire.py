"""Run each entire registered purchase programme on a single native history."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "forecast.py"))
BASE = run_path(str(F["REC"].parents[1] / "acquire.py"))
WARM = (7, 7, 33, 33, 65, 65)


def panel_books(key, panel, settings):
    seed, reverse = map(int, key.split("/"))
    sites = panel["sites"]
    bare = BASE["make_opening"](seed, bool(reverse), panel)
    result = {}
    for s in settings:
        hand = bare.a.hand.copy()
        hand[sites] = list(map(int, s))
        origin = BASE["LAB"]["Settlement"](replace(bare.a, hand=hand)).advance()
        result[s] = {}
        for name, (reader, word) in F["PROGRAMS"].items():
            bank = origin
            for u in (*WARM, *word, reader):
                bank, _ = BASE["pay"](bank, u, sites)
            assert len(bank.funding_log) == len(WARM) + len(word) + 1
            result[s][name] = {
                "books": [bank.words(v).tobytes().hex() for v in sites],
                "admissions": [
                    [
                        j
                        for (h, j), g in sorted(bank.funding_log.items())
                        if h == v and g == (1,)
                    ]
                    for v in sites
                ],
                "terminal": int(bank.stock[bank.a.sink]),
            }
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates the archive.")
    settings = sorted(json.loads((HERE / "forecast.json").read_text())["centre"])
    panels = F["R"]["load"](F["REC"].parents[2] / "books.json.gz")
    data = {key: panel_books(key, panel, settings) for key, panel in panels.items()}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("648 uninterrupted preparations and their complete local books reproduced.")
