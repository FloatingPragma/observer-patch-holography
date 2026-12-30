"""Acquire each phase separately, freezing forecasts before the seven-dose test."""

from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
bench = run_path(str(HERE / "common.py"))
if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record-six"], ["--record-seven"]):
        raise SystemExit(
            "Enable assertions. Use --record-six and --record-seven once in that order, with forecast.py between."
        )
    if sys.argv[1:] == ["--record-six"]:
        bench["archive"](6, True)
    elif sys.argv[1:] == ["--record-seven"]:
        assert (HERE / "forecast.json.gz").is_file()
        bench["archive"](7, True)
    else:
        bench["archive"](6, False)
        bench["archive"](7, False)
