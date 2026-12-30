"""Repeat the 63 in-flight purchases with two units in the pilot's single admission."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent

if __name__ == "__main__":
    run_path(str(HERE.parent / "acquire.py"))["run"](HERE / "books.json.gz", amount=2)
