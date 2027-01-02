"""All cases needed at three states, with exact attaining examples."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
from itertools import product

here = Path(__file__).resolve().parent
four = run_path(str(here.parent / "four_states/analytic.py"))
two = run_path(str(here / "two.py"))
remaining = {
    "00001": {"00012", "00112"},
    "000110": {"00122", "01122"},
    "001110": {"00112", "00122"},
    "0011000": {"00112"},
    "0101110": {"01022"},
    "010100": {"01012"},
    "0110111": {"01102"},
}


def check():
    shortest = list(four["shortest"]())
    assert shortest == list(two["obstructions"]())
    assert len(set(shortest)) == 16
    unexcluded = {}
    for w in shortest:
        patterns = {
            "".join(map(str, h[:5])) for h in four["assignments"](w) if max(h) < 3
        }
        if patterns:
            unexcluded[w] = patterns
    assert unexcluded == remaining
    for w, H in remaining.items():
        print(w, sorted(H))
    # A three-state clock with one random departure at B.
    assert (
        max(Q(k, 5) ** k * Q(5 - k, 5) ** (5 - k) for k in range(1, 5))
        == Q(4, 5) ** 4 / 5
    )
    assert Q(4, 5) ** 4 / 5 == Q(256, 3125)

    def run(choices):
        trial = ""
        state = 0
        it = iter(choices)
        for _ in range(5):
            trial += "1" if state == 2 else "0"
            if state == 1:
                state = next(it)
            else:
                state = int(state == 0)
        return trial

    assert sum(run(pair) == "00001" for pair in product((0, 2), repeat=2)) == 1


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
