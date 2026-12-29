"""Reproduce the two serial chamber comparisons and the held continuation."""

from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
METER = runpy.run_path(str(HERE / "contact.py"))
TIME = runpy.run_path(str(HERE / "timing.py"))
C = METER["C"]
load = C["load"]


def audit(data, collectors, small):
    sizes, forecast, complete, anchor, match = C["readout"](data, collectors)
    paths = C["audit"](data, collectors, forecast, complete)
    assert sizes[:7] == ([82, 82, 28, 2, 2, 1, 1] if small else [82, 82, 28, 28, 2, 2, 1])
    assert len(forecast) == 65 and sum(map(sum, complete)) == (307 if small else 343)
    assert sum(sum(x) for j, (_, x) in forecast if j >= 48) == (46 if small else 60)
    assert sum(map(sum, complete[-24:])) == (128 if small else 156)
    # The alternative detector uses neither the path nor the launch labels.
    answer = METER["verify"](data, anchor)
    assert answer == list(zip(data["sources"][48:], complete[-24:], strict=True))
    layers = C["histories"](anchor, match)
    baseline = C["count"](layers)
    assert baseline[:2] == ((25441044, 10) if small else (36043976, 14))
    for mode in (None, 3, 2):
        panels = C["panels"](layers, complete[-24:], mode)
        if small:
            assert panels[41][1:] == (768, 15, 9)
            assert panels[57][1:] == (256, 15, 12)
            assert panels[63][1:] == (2, 22, 24)
            assert all(n > 1 for _, n, _, _ in panels)
        else:
            assert panels[41][1:] == (2, 24, 23)
            assert all((n == 1) == (m & 57 == 57) for m, n, _, _ in panels)
            assert all((signs == 24) == (m & 41 == 41) for m, _, signs, _ in panels)
    if small:
        assert paths[59][:3] == [14, 13, 48] and paths[60][:4] == [2, 13, 2, 41]
        # Check both histories survive and have the same continuation.
        other = data["sources"][48:].copy()
        other[11], other[12] = other[12], other[11]
        h = anchor
        for j, s in enumerate(other, 48):
            h, ticks = match(j, h, s)
            assert ticks == complete[j - 7]
        assert h == answer_end(data, match, anchor)
    return anchor


def answer_end(data, match, anchor):
    hand = anchor
    for j, source in enumerate(data["sources"][48:], 48):
        hand, _ = match(j, hand, source)
    return hand


def verify():
    serial = load(HERE / "serial.json.gz")
    big = load(C["LAB"] / "books.json.gz")
    collectors = set(load(C["LAB"] / "tasks.json.gz")["collectors"])
    anchor = audit(big, collectors, False)
    alternate = list(big["frames"])
    for j, other in enumerate(serial["swapped"], 67):
        frame = alternate[j]
        changes = {int(k) for k in frame.keys() | other.keys() if frame.get(k) != other.get(k)}
        assert changes and changes <= set(big["ring"])
        alternate[j] = other
    responses = METER["verify"](dict(big, frames=alternate), anchor)
    assert responses[19:21] == [(1, (5, 4, 4, 4, 4, 4)), (5, (0, 0, 0, 0, 1, 1))]
    small = serial["small"]
    anchor = audit(small, set(small["collectors"]), True)
    longer = load(HERE / "long.json.gz")
    assert longer["frames"][:72] == small["frames"]
    assert longer["sources"] == small["sources"] + [1, 4, 0, 3, 5, 2] * 12
    answer = METER["verify"](longer, anchor)
    held = answer[24:]
    assert len(held) == 72 and sum(sum(x) for _, x in held) == 482
    assert [s for s, _ in answer] == longer["sources"][48:]
    for (_, ticks), frame in zip(answer, longer["frames"][48:], strict=True):
        assert ticks == tuple(sum(b >= 3 for b in bytes.fromhex(frame.get(str(u), "")))
                              for u in longer["ring"])
    assert METER["census"]() == 4374
    TIME["check"]()
    rows = TIME["read"](longer, set(longer["collectors"]))
    assert len(rows) == 420
    cycle = TIME["obstruction"](rows, 3, True)
    assert cycle and any(j > 72 for j, *_ in cycle)
    return cycle


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Both series, swapped grants and clock witnesses pass. Held violation", verify())
