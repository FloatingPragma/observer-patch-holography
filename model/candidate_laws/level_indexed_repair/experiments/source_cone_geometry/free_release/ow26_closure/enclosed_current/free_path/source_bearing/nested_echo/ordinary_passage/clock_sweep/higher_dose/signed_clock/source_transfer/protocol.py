"""Select every 18/35 prefix strictly before the final free-flight landing."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PASSAGE = HERE.parents[3]
BASE = run_path(str(PASSAGE / "forecast.py"))
FREE_READ = run_path(str(BASE["FREE"] / "read.py"))
BUDGETS = (0, 92, 94, 95, 97, 98, 100, 128)


def cuts(books, roster, sink):
    flight, _ = FREE_READ["recorded_route"](9, books, roster, sink)
    positions = Counter()
    cases = {}
    for payer, payee in zip(flight[:-2], flight[1:-1]):
        for home in (payer, payee):
            if home in (18, 35):
                positions[home] += 1
                page = positions[home]
                cases[f"{home}/{page}"] = home, list(bytes.fromhex(books[str(home)])[:page])
    return flight, cases
