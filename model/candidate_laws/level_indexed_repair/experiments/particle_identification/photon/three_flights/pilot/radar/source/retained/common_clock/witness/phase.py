"""Cross start phase and stored work independently on four timed guides."""

from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE / "acquire.py"))
A = W["A"]


def acquire(width):
    panels = {}
    for sense in (1, -1):
        for key, opening, loc, _, _ in A["openings"](width, sense):
            raw = A["pulse"](opening, loc, 0, True)
            trials = {}
            for site in (164, 1947):
                bank = opening
                for _ in range(3):
                    bank = A["TURN"]["discharge"](bank, loc, site)
                assert (bank.stock[:-1] == opening.stock[:-1]).all()
                assert (bank.hand == opening.hand).all()
                before = A["pages"](opening, loc)
                trials[str(site)] = {
                    "commands": A["TURN"]["increments"](before, A["pages"](bank, loc)),
                    "shots": {
                        str(k): W["expose"](bank, loc, 0, 0, 14, 0, 0, 1935, k)
                        for k in (2, 5, 8)
                    },
                }
            panels[f"{sense}/{key}"] = {"bare": raw, "cross": trials}
    return panels


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use enabled assertions. --record creates a new archive.")
    data = acquire(2)
    assert data == acquire(3)
    A["archive"]("phase", data, HERE)
