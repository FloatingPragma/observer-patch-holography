"""Construct the controls by rotating only the input recipes around C."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
p = run_path(str(HERE.parent / "program.py"))
menus = p["menus"]()
C = p["root"]
doors = p["chart"](C)
homogeneous = {
    label: sum((Counter(menus[f"{label}/{i}"]) for i in range(3)), Counter())
    for label in ("U", "B")
}
common = homogeneous["U"] & homogeneous["B"]
early = {k: v - common for k, v in homogeneous.items()}
assert early == {"B": Counter({C: 3}), "U": Counter(doors)}
programs = {"blank": {}}
for n in range(4):
    programs[f"first/{n}"] = sum(
        (Counter(menus[f"{'U' if i < n else 'B'}/{i}"]) for i in range(3)), Counter()
    )
for name, angles in (("aligned", (0, 0, 0)), ("duplicate", (0, 0, 1))):
    for source in ("U", "B"):
        programs[name + "/" + source] = sum(
            (Counter(menus[f"{source}/{i}"]) for i in angles), Counter()
        )
programs.update({label + "/early": funds for label, funds in early.items()})
