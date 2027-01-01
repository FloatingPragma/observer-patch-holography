"""All binary partitions of the six records. Exact positive-matrix calibration."""

from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

R = run_path(str(Path(__file__).with_name("reciprocity.py")))
CODES = (1, 2, 5, 6, 7, 7)
BOUND = F(1, 24)


def mix(u, v, p):
    return tuple(p*a+(1-p)*b for a, b in zip(u, v, strict=True))


def cut(mask, third):
    # One plus endpoint and one minus endpoint per pair crossing the cut.
    plus = sum(mask)
    row = []
    for v in R["V"]:
        row.append(sum(F(third[v], 2*plus) if kept else -F(third[v], 2*(6-plus))
                       for w, kept in zip(CODES, mask, strict=True) if w == v))
    return tuple(row)


def panel(effects):
    def ask(w, j):
        return sum(x*effects["S"+str(j)][v] for x, v in zip(w, R["V"], strict=True))

    def coords(w):
        assert ask(w, 3) == 0
        return ask(w, 0), ask(w, 1)-ask(w, 2), ask(w, 4)-ask(w, 7)

    def gap(w):
        return ask(w, 5)-ask(w, 6)

    rows = {mask: cut(mask, effects["S3"]) for mask in product((0, 1), repeat=6)
            if 0 < sum(mask) < 6}
    assert len(rows) == 62
    for j in R["SHARP"]:
        mask = tuple(int(effects["S"+str(j)][v] == effects["S3"][v]) for v in CODES)
        assert coords(rows[mask]) == R["B"]["STATES"][j]
    for a, b, expected in ((1, 6, (0, F(6, 5), F(-6, 5))), (5, 2, (0, F(6, 5), F(6, 5)))):
        assert R["TURN"][R["TURN"][a]] == b
        left = rows[tuple(int(k == a) for k in CODES)]
        right = rows[tuple(int(k != b) for k in CODES)]
        assert gap(left) == -gap(right) != 0
        combined = mix(left, right, F(1, 2))
        assert gap(combined) == 0 and coords(combined) == expected

    unique = set(rows.values())
    section = {v for v in unique if gap(v) == 0}
    for v, w in product(unique, repeat=2):
        if gap(v) > 0 > gap(w):
            section.add(mix(v, w, gap(w)/(gap(w)-gap(v))))
    assert len(section) == 165
    states = set()
    for w in section:
        z, r, t = coords(w)
        assert tuple(R["B"]["dot"](a, (z, r, t))/8 for a in R["B"]["G"]) == w
        assert z*z+(r*r+t*t+2*BOUND*abs(r*t))/3 <= 1
        states.add((z, r, t))
    assert len(states) == 165
    columns = set(product((-1, 1), repeat=5))
    assert {tuple(g[v] for v in R["V"]) for g in effects.values()} <= columns
    for column in columns:
        z, r, t = R["B"]["image"](column)
        assert z*z+3*(r*r+t*t+2*BOUND*abs(r*t)) <= 64
    return states


if __name__ == "__main__":
    panels = [panel(e) for e in R["observed"]()]
    assert len(panels) == 3 and panels[0] == panels[1] == panels[2]
    print("62 cuts, 165 section points, 32 binary columns, 3 mounts. Sharp bound 1/24.")
