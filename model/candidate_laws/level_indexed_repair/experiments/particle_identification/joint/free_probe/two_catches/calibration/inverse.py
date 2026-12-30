"""Take fresh door readings after the two flights on all seven-payment preparations."""

import gzip
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
p = run_path(str(HERE / "common.py"))
PANEL = (
    32674321,
    32674423,
    32674416,
    32674377,
    32674418,
    32674429,
    32674420,
    32674325,
    32674430,
)


def acquire(width):
    engine = run_path(str(HERE.parents[1] / "acquire.py"))

    def inquiry(base, pay):
        first, first_books = pay(base, {p["C"]: 1})
        second, second_books = pay(first, {p["L"]: 1})
        _, survey = pay(second, dict.fromkeys(PANEL, 2), limit=2)
        return [first_books, second_books, survey]

    runs = engine["base"]["acquire"](width, p["menus"](7), inquiry=inquiry, tail=100)
    held = p["load"](HERE / "seven.json.gz")
    result = {}
    for mode, r in runs.items():
        result[mode] = {}
        for k, (prep, (first, second, survey)) in r["rows"].items():
            old, (a, b) = held[mode][k]
            assert {str(u): v for u, v in prep.items()} == old
            assert {str(u): v for u, v in first.items()} == a
            assert {str(u): v for u, v in second.items()} == b[str(p["L"])]
            result[mode][k] = survey
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record once.")
    data = acquire(2)
    assert data == acquire(3)
    raw = p["compressed"](data)
    path = HERE / "inverse.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(raw)
    assert gzip.decompress(path.read_bytes()) == gzip.decompress(raw)
    print("All 1320 fresh nine-station inquiries agree at both widths.")
