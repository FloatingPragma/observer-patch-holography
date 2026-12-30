"""Test a length predicted on the first baseline against independent H–X echoes."""

from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CLOCK = run_path(str(HERE.parent / "reciprocal.py"))
MOTION = run_path(str(HERE.parents[1] / "source_motion/read.py"))
TRAIN = CLOCK["TRAIN"]
D2 = F(95, 6144)  # (1/8)^2 times the registered squared work-distance ratio
BRACKET = (F(1243, 10000), F(1244, 10000))


def contains_prediction(bounds):
    """Compare positive sqrt(D2) to rational open endpoints, without rounding."""
    if bounds is None:
        return False
    lo, hi = bounds
    return (lo is None or lo <= 0 or lo * lo < D2) and (
        hi is None or (hi > 0 and D2 < hi * hi)
    )


def check_ruler(survey, edge):
    h, x = edge
    _, buyers = MOTION["compare"](survey)
    chart = survey["roster"]
    (t,) = [s for s in buyers if s % 1_000_000 == 788043]
    other = set(chart[str(h)]["doors"]) & set(chart[str(h)]["incoming"]) & set(buyers)
    assert other - {t} == {x}
    assert x not in chart[str(t)]["doors"]
    work = run_path(str(MOTION["SOURCE"].parents[1] / "read.py"))["calibration"](
        survey["survey"], buyers, chart
    )[96]
    assert (work[h, t], work[h, x], work[t, x]) == (F(2, 3), F(95, 144), F(71, 72))
    assert work[h, x] / work[h, t] / 64 == D2


def measured_prefix(panel, trial, sequence):
    edge = tuple(sequence["edge"])
    chart = panel["roster"]
    initial = trial["opening_bids"]
    price = TRAIN["SOURCE"]["price"]
    ticks = defaultdict(int)
    outcomes, quiet = [], []
    for row in sequence["rounds"]["on_reply"]:
        _, delay = TRAIN["read_round"](row["words"], chart, ticks, edge)
        assert bool(row["returned"]) == (delay is not None)
        engaged = tuple(bool(row["words"].get(str(s))) for s in panel["sources"])
        restored = row["bids"] == initial
        assert price(row["bids"], panel["sources"], chart) == price(
            initial, panel["sources"], chart
        )
        if (
            delay is not None
            and not any(engaged)
            and restored
            and len(quiet) == len(outcomes)
        ):
            quiet.append(row)
        outcomes.append((delay, engaged, restored))
    return outcomes, quiet


def check_arm(panel, survey, arm):
    trial = panel["trials"][arm]
    controls = trial["continuation"]
    edge = tuple(controls["4"]["edge"])
    check_ruler(survey, edge)
    assert survey["arms"][arm]["formation"] == trial["formation"]
    assert survey["arms"][arm]["bids"] == trial["opening_bids"]
    assert set(controls) == {"4", "6", "8"}
    chart = panel["roster"]
    prepared, prefixes = {}, {}
    formed = arm == "C3"
    for budget, sequence in controls.items():
        assert tuple(sequence["edge"]) == edge
        assert sequence["opening_clocks"] == [[0, 0], [1, 1] if formed else [0, 0]]
        outcomes, rows = measured_prefix(panel, trial, sequence)
        spans = [x[0] for x in outcomes]
        assert spans == ([1, 4] if formed else [None] if budget == "4" else [2, 2])
        expected_prefix = int(formed) if budget == "4" else 2
        assert len(rows) == expected_prefix
        if formed and budget == "4":
            assert outcomes[1] == (4, (False, True), False)
        prefixes[budget] = rows
        if rows:
            prepared[budget] = CLOCK["prepare"](rows, chart, edge, "echo")

    training = [
        f for budget in ("4", "6") if budget in prepared for f in prepared[budget][0]
    ]
    held = prepared["8"][0]
    joint = training + held
    transit = CLOCK["project"](joint, 3)
    assert (
        transit == CLOCK["project"](training, 3) == (0, F(2, 3) if formed else F(1, 3))
    )
    assert contains_prediction(transit) and transit[1] < 1

    # At the fixed length, a held strict half-plane cuts the open training
    # region iff its reverse is possible. A constant zero would exclude the
    # whole region and is necessarily absent given the joint witness below.
    cuts = [
        f
        for f in held
        if contains_prediction(CLOCK["project"](training + [tuple(-v for v in f)], 3))
    ]
    assert cuts == ([] if formed else [(F(-3), 4, 1, 0)])
    assert (
        [r["words"] for r in prefixes["8"]] == [r["words"] for r in prefixes["6"]]
    ) == formed
    fixed_rate = CLOCK["project"]([(c + q, 0, o, d) for c, q, o, d in joint], 3)
    assert contains_prediction(fixed_rate) == formed

    # Every coefficient is affine. Strict feasibility at both rational ends
    # proves feasibility at the enclosed irrational travel time, including
    # extension to all ticket and local endpoints by interpolation.
    assert BRACKET[0] ** 2 < D2 < BRACKET[1] ** 2
    witness = (F(1), F(-1, 2)) if formed else (F(3, 4), F(1, 8))
    for d in BRACKET:
        assert all(CLOCK["accepts"](case, *witness, d) for case in prepared.values())
        if not formed:
            reject = (F(5, 8), F(1, 4))
            assert CLOCK["accepts"](prepared["6"], *reject, d)
            assert -3 + 4 * reject[0] + reject[1] < 0
            assert not CLOCK["accepts"](prepared["8"], *reject, d)
    return transit, witness, cuts


def main():
    path = HERE / "books.json.gz"
    books = TRAIN["load"](path)
    survey = TRAIN["load"](MOTION["HERE"] / "books.json.gz")
    assert books["14"] == books["18"]
    for width, panel in books.items():
        for arm in ("C3", "blank", "direct"):
            result = check_arm(panel, survey[width], arm)
            print(
                f"Width {width}, {arm}: transit, joint clock witness, held cut = {result}"
            )
    print("Archive SHA-256", sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
