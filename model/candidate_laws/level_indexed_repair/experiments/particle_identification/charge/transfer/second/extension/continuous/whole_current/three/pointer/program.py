"""Control programs for the five paid workers running with their exterior live."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
base = run_path(str(HERE.parent / "program.py"))
phase = run_path(str(HERE.parents[1] / "matched_intake/working_phase/read.py"))
PATH, GAIN = phase["PATH"], phase["GAIN"]
C, W = PATH[:2]
programs = base["menus"]()
assert not any(set(funds) & set(PATH) for funds in programs.values())
assert set(PATH) <= base["residents"] - base["Q"].keys()
programs.update({f"inlet/{i}": {u: 1} for i, u in enumerate(PATH)})
programs.update({"CC": {C: 2}, "WW": {W: 2}, "CW": {C: 1, W: 1}})
programs.update(
    {
        f"single/{u}": {u: 1}
        for u in sorted(base["Q"])
        if u not in (base["A"], base["D"])
    }
)
