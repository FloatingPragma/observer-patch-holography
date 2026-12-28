"""Score the timed receipts and the separate two-mode prediction."""

import gzip
import json
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "energy" / "guide_balance" / "reactions"))
from relay import past, tape_graph


def books(relative):
    with gzip.open(HERE.parent / relative) as raw:
        return json.load(raw)


def check_receipts():
    archive = books("isolated_receiver/books.json.gz")
    x, y, w = (archive[k] for k in ("X", "Y", "W"))
    assert (x, y, w) == (32670726, 32670751, 32670746)
    clock_open, clock_close = archive["opening"], archive["shutter"][-2]
    assert (clock_open, clock_close) == (32670741, 32670731)
    tracks = {
        "prompt": (clock_open, y, clock_close),
        "delayed": (clock_open, clock_close, y),
        "blank": (clock_open, clock_close),
    }
    witness_words = {timing: set() for timing in tracks}
    second_credit = {timing: set() for timing in tracks}
    for i, arm, timing in product(range(3), range(2), tracks):
        row = archive["cases"][f"{i}/{arm}/silent/{timing}"]
        par, issues, got, credit = tape_graph(row["books"], archive["roster"])
        ordered = sorted(
            (credit[e], u) for (u, v, n), (e, mark) in got.items() if v == w
        )
        assert ordered == list(enumerate(tracks[timing], 1))
        raw = row["books"][str(w)]
        witness_words[timing].add(raw)
        (event,) = [e for (u, v, n), (e, _) in got.items() if v == w and credit[e] == 2]
        second_credit[timing].add(raw[: 2 * event[1]])
        if timing == "blank":
            assert (y, w, 1) not in issues
            continue
        arrival, mask = got[y, w, 1]
        assert mask == 0 and (y, w, 2) not in got
        source, relay = row["source"], archive["arms"][arm][1]
        assert source == archive["inputs"][i]
        source_intake = got[source, x, 1][0]
        relay_issue = issues[x, relay, 1][0]
        assert source_intake in past(par, relay_issue)
        assert relay_issue in past(par, issues[y, w, 1][0])
        for step in zip(archive["shutter"], archive["shutter"][1:]):
            assert (*step, 1) in got
        close = got[clock_close, w, 1][0]
        assert (close in past(par, arrival)) == (timing == "delayed")

    assert witness_words == {
        "prompt": {"0403000501"},
        "delayed": {"0405000301"},
        "blank": {"040500"},
    }

    assert second_credit == {"prompt": {"0403"}, "delayed": {"0405"}, "blank": {"0405"}}
    # In a Hilbert-space description with these distinct permanent journal
    # entries, tracing the entry multiplies |i><j| by this Kronecker delta.
    keys = [next(iter(second_credit[t])) for t in ("prompt", "delayed")]
    for i, j in product(range(2), repeat=2):
        survives = keys[i] == keys[j]
        assert survives == (i == j)
        # A frequency shift multiplies |i><j| by the Laurent monomial
        # u_i / u_j, where u_k = exp(i delta t_k). All surviving exponents
        # vanish identically; this tests the identity on the full basis.
        if survives:
            assert all(int(i == k) - int(j == k) == 0 for k in range(2))

    # Same marked timing, different funding history. Compare the first relay
    # that carried bit 1 to the writer, before the page reached W.
    marked = books("continuation/page/books.json.gz")
    substitutes = books("continuation/page/control.json.gz")
    for i, arm in product(range(3), range(2)):
        _, relay, mid, endpoint = archive["arms"][arm]
        assert endpoint == y
        reference = marked["cases"][f"relay/{arm}/{i}"]
        imitation = substitutes["cases"][f"imitate/{arm}/{i}"]
        for u in (y, clock_open, *archive["shutter"]):
            assert reference["books"].get(str(u)) == imitation["books"].get(str(u))
        assert reference["readings"] == imitation["readings"]
        assert reference["readings"][1]["page"] == [mid, 1 + int(i == arm)]
        for genuine, row, mapping in (
            (True, reference, marked),
            (False, imitation, substitutes),
        ):
            par, issues, got, credit = tape_graph(row["books"], mapping["roster"])
            target = got[y, w, 1][0]
            assert credit[target] == 2
            named = [
                e
                for (u, v, n), (e, mark) in issues.items()
                if (u, v) == (relay, mid) and mark == 1 and e in past(par, target)
            ]
            (emission,) = named
            assert credit[emission] == int(genuine)
            assert any(u == x for u, _ in past(par, emission)) == genuine


# Rows of the proposed lossless isometry times two. A real sign convention
# for the output ports suffices. The late-path phase rotates the second
# coordinate of the source density matrix before this map.
ROWS = ((1, 0), (1, 0), (1, 1), (1, -1), (0, 1), (0, -1))


def probabilities(early, real, imag, cos, sin):
    """Six unconditional outputs with c=rho_EL and analyzer phase theta."""
    late = 1 - early
    assert real**2 + imag**2 <= early * late and cos**2 + sin**2 == 1
    overlap = real * cos - imag * sin
    cells = tuple(
        (u * u * early + v * v * late + 2 * u * v * overlap) / 4 for u, v in ROWS
    )
    assert sum(cells) == 1 and min(cells) >= 0
    return cells


def check_forecast():
    half, quarter, eighth = F(1, 2), F(1, 4), F(1, 8)
    assert [[sum(row[i] * row[j] for row in ROWS) for j in (0, 1)] for i in (0, 1)] == [
        [4, 0],
        [0, 4],
    ]
    axes = ((1, 0), (0, 1), (-1, 0), (0, -1), (F(3, 5), F(4, 5)))
    for axis in axes:
        # Sharp states and their classical mixtures can all be prepared with a
        # one-bin journal; changing their relative phase has no observable effect.
        for early in (F(0), F(1), quarter, half):
            cells = probabilities(early, 0, 0, *axis)
            assert cells == (
                early / 4,
                early / 4,
                quarter,
                quarter,
                (1 - early) / 4,
                (1 - early) / 4,
            )
    for real, imag in ((half, 0), (0, half), (F(3, 10), F(2, 5)), (0, 0)):
        for cos, sin in axes:
            plus = probabilities(half, real, imag, cos, sin)
            minus = probabilities(half, -real, -imag, cos, sin)
            assert plus[:2] == plus[-2:] == (eighth, eighth)
            assert plus[2:4] == minus[2:4][::-1]
            d = ((plus[2] - plus[3]) - (minus[2] - minus[3])) / 2
            assert d == real * cos - imag * sin
    assert probabilities(half, half, 0, 1, 0)[2:4] == (half, 0)
    assert probabilities(half, half, 0, 0, 1)[2:4] == (quarter, quarter)
    # Losing one event changes signed port weight by at most one, whether it
    # was middle +, middle -, or a side bin. Convexity gives the rate bound.
    weights = (0, 0, 1, -1, 0, 0)
    assert max(abs(k) for k in weights) == 1
    # Exact stress test for one in eight lost from each middle bright port.
    a = probabilities(half, half, 0, 1, 0)
    b = probabilities(half, -half, 0, 1, 0)
    observed = ((a[2] - eighth - a[3]) - (b[2] - (b[3] - eighth))) / 2
    assert observed == F(3, 8) and abs(observed - half) == (eighth + eighth) / 2


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    check_receipts()
    check_forecast()
    print(
        "18 silent shutter exposures and 6 marked original/substitute pairs verified."
    )
    print(
        "Balanced six-output forecasts, phase reversal, both quadratures and loss bound verified."
    )
