"""Repeat every original funding cut for single admissions of three and four units."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent

if __name__ == "__main__":
    run = run_path(str(HERE.parents[1] / "acquire.py"))["run"]
    for amount in (3, 4):
        run(HERE / f"books-{amount}.json.gz", amount)
