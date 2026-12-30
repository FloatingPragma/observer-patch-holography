"""Re-use the prior inlet multiplicities, admitted simultaneously with the exterior live."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
p = run_path(str(HERE / "program.py"))
plans = run_path(str(p["phase"]["HERE"] / "parts_program.py"))["programs"]()
programs = {"blank": {}}
for name, sequence in plans.items():
    # A direct grant at C controls for the earlier caught payment.
    counts = Counter(p["PATH"][0 if j == "caught" else j] for j in sequence)
    programs[name if name != "one-original" else "one-C"] = dict(counts)
assert len(programs) == 25
