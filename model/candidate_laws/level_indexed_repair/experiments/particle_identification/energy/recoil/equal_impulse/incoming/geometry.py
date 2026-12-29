"""Registered incoming paths and the four-site lead to the earlier target opening."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
COAST = run_path(str(HERE.parent / "coast" / "geometry.py"))
whole, fixture, exact = (COAST[k] for k in ("whole", "fixture", "exact"))


def entrance():
    lead = (2038, 2037, 2042, 2027)
    signal = (
        1922,
        1733,
        1734,
        1729,
        1920,
        1569,
        1574,
        1571,
        1592,
        1581,
        1938,
        1943,
        1936,
        2033,
        2038,
    )
    h, f = signal[0], signal[-1]
    p = whole.chart(h)[(whole.chart(h).index(signal[1]) + 1) % 3]
    dump = whole.chart(h)[(whole.chart(h).index(p) + 1) % 3]
    last = whole.chart(f)[(whole.chart(f).index(lead[1]) - 1) % 3]
    returns = {
        u: whole.chart(u)[(whole.chart(u).index(f) + 1) % 3] for u in (signal[-2], last)
    }
    _, busy, _ = fixture(2000)
    for port in (0, 2, 4):
        line = COAST["rail"](port)
        busy.update(line["signal"])
        busy.add(line["dump"])
        for n in (4, 6, 12, 18):
            busy.update(line["pilots"][n])
    blocked = busy | set(signal[1:]) | set(lead) | set(returns.values()) | {dump}
    pilots = {}
    for n in (8, 10, 12, 14, 16, 18):
        arm = next(exact(h, p, n - 1, blocked, last), None)
        if arm is not None:
            pilots[n] = (*arm, f)
    assert {8, 12, 16, 18} <= pilots.keys()
    assert all(set(route) & set(signal) == {h, f} for route in pilots.values())
    return dict(
        start=h,
        finish=f,
        science=signal,
        pilots=pilots,
        lead=lead,
        sourceDump=dump,
        returnDump=returns,
    )


if __name__ == "__main__":
    print(entrance())
