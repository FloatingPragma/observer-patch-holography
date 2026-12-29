"""Identify the centre reached by a sampled diagonal adjoint frame. Angles in turns."""

from fractions import Fraction as F


def principal(turn):
    return (turn + F(1, 2)) % 1 - F(1, 2)


def distance(first, second):
    return max(abs(principal(a - b)) for a, b in zip(first, second, strict=True))


def reference_frames(t):
    # Determinant-one diagonal lifts of the documented colour and weak paths.
    return ((-2 * t / 3, t / 3, t / 3), (-t / 2, t / 2))


def adjoint(angles):
    # Signed phases of the first-to-j off-diagonal frame components. The
    # diagonal axes are fixed and surveyed on this calibration example.
    return tuple((a - angles[0]) % 1 for a in angles)


def lifts(frame):
    n = len(frame)
    assert frame[0] == 0
    origin = -sum(frame) / n
    for k in range(n):
        yield tuple((a + origin + F(k, n)) % 1 for a in frame)


def endpoint(frames, travel_bound, read_error):
    n = len(frames[0])
    zero = (F(0),) * n
    assert frames[0] == frames[-1] == zero
    step = travel_bound + 2 * read_error
    assert 2 * step < F(1, n)
    chosen = zero
    for frame in frames[1:]:
        (candidate,) = (x for x in lifts(frame) if distance(chosen, x) <= step)
        chosen = candidate
    assert len(set(chosen)) == 1
    return int(n * chosen[0])


def read_path(times, error=F(0)):
    charts = ([], [])
    for i, t in enumerate(times):
        for chart, angles in zip(charts, reference_frames(t), strict=True):
            # Perturb interior readouts in a fixed labelled frame. Exact
            # endpoints express the common nominal opening and closing frames.
            delta = 0 if i in (0, len(times) - 1) else (-1) ** i * error
            shifted = list(angles)
            shifted[0] += delta
            shifted[-1] -= delta
            assert sum(shifted) == 0 and distance(angles, shifted) <= error
            chart.append(adjoint(shifted))
    return charts


def audit():
    times = [F(i, 8) for i in range(9)]
    colour, weak = read_path(times)
    for error in (F(0), F(1, 30)):
        c, w = read_path(times, error)
        assert endpoint(w, F(1, 16), error) == 1  # -I
        assert endpoint(c, F(1, 12), error) == 1  # exp(2πi/3) I
    # Same measured frames for the contractible competitor. The first
    # segment can go all the way around between its two sampled endpoints.
    folded = [times[0], *(t - 1 for t in times[1:])]
    assert read_path(folded) == (colour, weak)
    assert reference_frames(folded[-1]) == reference_frames(F(0))
    assert abs(folded[1] - folded[0]) / 2 > F(1, 16)

    # H^w projects to (-w mod 3, w mod 2). Only deck subgroups
    # containing a unit residue permit physical closure of this path.
    allowed = {}
    for generator in (1, 2, 3, 6):
        subgroup = {generator * k % 6 for k in range(6)}
        allowed[generator] = (
            any(w % 2 for w in subgroup),
            any(w % 3 for w in subgroup),
            any((w % 2, -w % 3) == (1, 1) for w in subgroup),
        )
    assert allowed == {
        1: (True, True, True),
        2: (False, True, False),
        3: (True, False, False),
        6: (False, False, False),
    }
    # At d=-1, z has an odd multiple of 1/12 turn. Squaring
    # reaches an H^k up to colour, where k is odd. Cubing that
    # deck element gives H^3 for every allowed branch.
    assert all(3 * k % 6 == 3 for k in range(1, 12, 2))
    print("Eight calibrated increments recover the weak minus and the colour third.")
    print(
        "Only the full deck subgroup closes both. An unsampled loop aliases every frame."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    audit()
