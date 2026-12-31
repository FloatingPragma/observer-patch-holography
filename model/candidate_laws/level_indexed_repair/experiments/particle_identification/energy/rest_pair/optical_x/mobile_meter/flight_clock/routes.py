"""Two return settings on the guide, four on the comparison arm."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE.parent / "chart.py"))
X, P, Y, T = (G[k] for k in ("X", "P", "Y", "END"))
U, E, V = 33360900, 33363974, 33363971
GUIDE = (*G["GUIDE"], T)
CLOCK = (X, 32676866, 32676871, 32676868, 32674307, 32674310, 32674309, 33360898, T)
SIDES = ((32670721, 32676864), (Y, 32674305),
         (32676868, 32676893), (32674307, 32674328), (32674309, 32674332),
         (33360898, 33360921))
ASSAYS = (0, 4, 12)
ROSTER = {*GUIDE, *CLOCK, U, E, V, *(v for u, v in SIDES)}
PEERS = G["PEERS"]


def routes(setting):
    turns = {u: v for i, (u, v) in enumerate(SIDES) if setting & (1 << i)}
    for arm in (GUIDE, CLOCK):
        walk = [X]
        for u, v in zip(arm[1:-1], arm[2:], strict=True):
            walk.append(u)
            if u in turns:
                assert PEERS(u)[PEERS(u).index(v)-1] == turns[u]
                walk.extend((turns[u], u))
        yield (*walk, T)
