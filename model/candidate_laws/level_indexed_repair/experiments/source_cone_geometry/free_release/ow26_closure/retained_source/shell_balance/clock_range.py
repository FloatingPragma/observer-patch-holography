"""Match the closed clock and range itinerary to the paid tickets of pulse 16."""

from collections import Counter
from pathlib import Path
from runpy import run_path


def check():
    reader = run_path(str(Path(__file__).resolve().parent / "marker_flights" / "read.py"))
    radar = reader["load"]("radar.json.gz")
    a, b, c = radar["homes"]
    result = radar["rows"]["02"]
    w = result["w"]
    shot = result["flights"][15]
    clocks = Counter({int(k): v[0] for k, v in shot["clock"].items()})
    assert clocks == {w: 26, a: 10, b: 14, c: 14}
    observed = []
    roles = {w: "W", a: "A", b: "B", c: "C"}
    edges = reader["flight"](w, shot["fresh"], radar["roster"], radar["collector"])
    for index, (_, payee, mask) in enumerate(edges, 1):
        if payee in roles:
            clocks[payee] += 1
            observed.append((index, roles[payee], clocks[payee]))
        if payee == w:
            assert mask & (16 | 2 | 4) == 16 | 2 | 4
            break
    assert observed == [
        (27, "B", 15), (39, "A", 11), (49, "B", 16),
        (51, "A", 12), (53, "A", 13), (55, "C", 15),
        (65, "C", 16), (67, "B", 17), (76, "W", 27),
    ]
    # Directed tickets establish order; edge counts do not set durations.
    print("W26 before issue. " + " → ".join(f"{name}{tick}" for _, name, tick in observed))
    print("Disjoint complete intervals inside W26–27: B15–16, A12–13, C15–16.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
