"""Replay integer probability tables with one final rounding unit of tolerance."""

from ...runner import check


def replay(*names):
    """Keep receipt metadata and units exact. Certificates use the stored integers."""

    def table(actual, expected):
        if type(expected) is int and type(actual) is int:
            if abs(actual - expected) > 1:
                raise ValueError(
                    "Joint frequency differs by more than one rounding unit"
                )
        elif (
            isinstance(expected, dict)
            and isinstance(actual, dict)
            and actual.keys() == expected.keys()
        ):
            for name in expected:
                table(actual[name], expected[name])
        elif isinstance(expected, list) and isinstance(actual, list):
            for a, b in zip(actual, expected, strict=True):
                table(a, b)
        else:
            check(actual, expected)

    def verify(actual, expected):
        a, t = actual.copy(), expected.copy()
        for name in names:
            table(a.pop(name), t.pop(name))
        check(a, t)

    return verify
