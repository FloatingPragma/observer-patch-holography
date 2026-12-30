"""Enumerate every admissible named local cut while the original science grant is in flight."""

from collections import defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PREP = run_path(str(HERE.parent / "forecast.py"))


def cases():
    stock, _, roster, sink, _ = PREP["survey"]()
    free = PREP["FREE"]
    books = PREP["BASE"]["load_file"](free / "held.json.gz")["202/1477"]["5/96/9"]
    original, _ = run_path(str(free / "read.py"))["recorded_route"](9, books, roster, sink)
    positions = defaultdict(int)
    result = {}
    for transfer, (payer, payee) in enumerate(zip(original, original[1:]), start=1):
        for home in (payer, payee):
            positions[home] += 1
            if home == 9 or transfer == len(original) - 1:
                continue
            prefix = tuple(bytes.fromhex(books[str(home)])[:positions[home]])
            name = f"{home}/{positions[home]}"
            assert name not in result
            result[name] = (home, list(prefix))
    # Every earlier event has an occupied working recipient for the mobile grant.
    assert all(stock[u] for u in original[:-1]) and stock[original[-1]] == 0
    return result


if __name__ == "__main__":
    arms = cases()
    print(len(arms), "in-flight funding cuts at", len({site for site, _ in arms.values()}),
          "distinct observers other than buyer 9.")
