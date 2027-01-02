"""Supplied initial directions for the matched two-route experiments."""
from itertools import product
from pathlib import Path
from runpy import run_path

F = run_path(str(Path(__file__).with_name("fork.py")))
O, SWITCH = 4468, 4466
DIGEST = "65c38ea42a6c959c1d6c21e94b675a39d78d76110e9528bbed8ce30452a1e0a2"

NEAR = "6834fdaf3e607443aaa853529dd0042865975a7c605e0a24b3d4a88fd7eaf2c6"


def commands(near=False):
    source = ("nearby", NEAR) if near else ("doors", DIGEST)
    reference, short, long, first, second = map(dict, F["read"](*source))
    for i, j in product(range(2), repeat=2):
        loop, tree = (short, long)[i], (first, second)[j]
        assert set(reference).isdisjoint(loop.keys() | tree.keys())
        assert loop.keys() & tree.keys() == {4471, SWITCH}
        assert loop[4471] == tree[4471] and (loop[SWITCH], tree[SWITCH]) == (2, 0)
        fixed = reference | loop | tree
        assert O not in fixed
        for door in (2, 0):
            yield [i, j, door], fixed | {SWITCH: door}
