"""Use the order of two restored replies to bound both sides on 1950's clock."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
source = run_path(str(HERE / "read.py"))
C = source["C"]
chart = C["G"]["R"]["P"]


def local(book, u):
    return [
        chart["peers"](u)[x] if x < 3 else -chart["inputs"](u, False)[x - 3]
        for x in bytes.fromhex(book[str(u)])
    ]


def check():
    source["main"]()
    records = C["G"]["load"](HERE / "marks.json.gz")
    limits = {}
    for key, trial in records.items():
        marks = list(map(int, key.split("/")))
        pilot = local(trial, 1945)
        receiver = local(trial, 1950)
        incidence = [pilot[:j].count(1950) for j, v in enumerate(pilot) if v == -1950]
        sent = [receiver[:j].count(-1945) for j, v in enumerate(receiver) if v == 1945]
        assert incidence == sent == marks
        assert receiver[: receiver.index(-1949)].count(-1945) == 23
        assert pilot.count(1950) == receiver.count(-1945)
        for m in marks:
            # At cut 190 the first subsequent pilot has issue ordinal 380.
            # Every later even issue has the same phase in the repeated books.
            even = m + 2 - m % 2
            k = (even - 380) // 2
            source_ordinal = 191 + k + 273
            receipt = even + 2 * (273 + 93)
            assert receipt <= receiver.count(-1945) and 0 <= k and source_ordinal <= 640
            limits[m] = source_ordinal, receipt
    assert limits[400] == (475, 1134) and limits[401] == (475, 1134)
    assert limits[437] == (493, 1170)
    assert limits[637] == (593, 1370)
    print("Withheld 1950 receipt 437 precedes F issue 493 and receipt 1170.")
    n = 2**21
    m = 437
    even = 438
    last_mark = m + 2 * n
    # The replicated second reply uses the same phase and is followed by
    # the same payer issue exactly n complete copies later. All other
    # contacts survive unchanged, including those at both bounds.
    first_inner = even + 732
    final_outer = first_inner + 2 * n
    assert first_inner < last_mark
    lower = Fraction(last_mark - first_inner, n)
    upper = Fraction(final_outer - m, n)
    assert (lower, upper) == (Fraction(4193571, 2097152), Fraction(4195037, 2097152))
    print("Inner 1950 ordinals", first_inner, last_mark, "outer", m, final_outer)
    print(
        "Common monotone dating, uniform received unit",
        lower,
        upper,
        float(lower),
        float(upper),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
