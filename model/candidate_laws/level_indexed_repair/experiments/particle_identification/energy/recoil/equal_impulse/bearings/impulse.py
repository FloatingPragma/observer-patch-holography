"""Bound the support impulse on the two observed passages through each fork."""

from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE / "read.py"))


def lower_root(q):
    scale = 10**12
    return F(isqrt(q.numerator * scale**2 // q.denominator), scale)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    science = READ["load"](HERE.parent / "books.json.gz")
    calibration = READ["load"](HERE / "books.json.gz")
    near, priority = (
        {int(k): v for k, v in science[name].items()} for name in ("near", "priority")
    )
    for port, fork in ((2, 1896), (4, 1960)):
        legs = READ["directions"](science, port, fork)
        arm = science["trials"][f"1/{port}/0"]
        states, ambiguous, *_ = READ["follow"](arm, near, priority)
        assert not ambiguous and len(states) == 1
        ((_, routes),) = states
        target, driver = routes

        def transit(path):
            assert path.count(fork) == 1
            i = path.index(fork)
            return path[i - 1], path[i + 1]

        a, b, c = legs
        assert transit(target) == (a, b) and transit(driver) == (b, c)
        # Match the complete book, including the fact that both participants
        # entered and left through these spokes and no third job crossed here.
        word = bytes.fromhex(arm["pages"][str(fork)])
        assert sorted(priority[fork][w - 3] for w in word if w >= 3) == sorted((a, b))
        assert sorted(near[fork][w] for w in word if w < 3) == sorted((b, c))
        for extended in (0, 1):
            mat = READ["matrix"](science, calibration, port, fork, extended, 1, legs)
            assert all(mat[i][j] > 0 for i in range(3) for j in range(3))
            cosine2 = min(
                mat[i][j] ** 2 / (mat[i][i] * mat[j][j])
                for i in range(3)
                for j in range(i)
            )
            cosine = lower_root(cosine2)
            bound = lower_root((1 + 2 * cosine) / 3)
            assert bound > (F("0.7745966") if not extended else F("0.76377"))
            print(
                fork,
                4 + extended,
                "stations; support impulse / sum of all four momentum magnitudes >=",
                float(bound),
            )

    # In an alternative planar 120-degree bearing assignment, the squared
    # norm of 2 a + (1+1) b + 2 c is zero; the incoming/outgoing magnitude
    # multisets coincide. Every common isotropic one-body energy then balances.
    weights = (2, 1 + 1, 2)
    assert (
        sum(x * x for x in weights)
        - sum(x * y for i, x in enumerate(weights) for y in weights[:i])
        == 0
    )
    assert sorted((2, 1)) == sorted((1, 2))


if __name__ == "__main__":
    main()
