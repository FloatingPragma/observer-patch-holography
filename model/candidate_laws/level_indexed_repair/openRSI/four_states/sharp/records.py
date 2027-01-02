"""Reapply the seven-answer test with the sharp four-state ceiling."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path


def check():
    base = run_path(str(Path(__file__).resolve().parents[1] / "records.py"))
    base["check"]()
    c = Q(4, 5) ** 5
    limits = []
    for j, w in enumerate(base["rotations"](base["SLOW"])):
        trial = (w * 8)[:57]
        if j <= 4:
            start = (2 if j <= 2 else 4) - j
            a, b = "010100100", "0100100101"
            pieces = (
                [a, "1", b] + ["00100101"] * 4
                if j <= 2
                else [b] + ["00100101"] * 4 + ["0010", a]
            )
            bound = Q(1)
            for piece in pieces:
                if piece in (a, b):
                    assert not list(
                        run_path(
                            str(Path(__file__).resolve().parents[1] / "analytic.py")
                        )["assignments"](piece)
                    )
                    bound *= Q(1, 4)
                elif len(piece) > 4:
                    assert base["dc"](piece) > 4
                    bound *= c
        else:
            start = max(6 - j, 0)
            pieces = ["00100101"] * 7
            if j == 7:
                pieces[0] = "0100101"
            assert all(base["dc"](piece) > 4 for piece in pieces)
            bound = c**7
        assert trial[start:].startswith("".join(pieces))
        limits.append(bound)
    assert max(limits) == c**4 / 16 < Q(721, 10**6) < Q(1, 1296)
    assert limits[7] == limits[6] == c**7 < Q(406, 10**6)
    print(
        "Sharp theorem on the measured phases", limits[7], "and any phase", max(limits)
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
