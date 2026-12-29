"""Recover the landmark encounters between consecutive returns on the caller's book."""

from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path


def excursions(bank, arm, reader):
    trial = bank["rows"][arm]
    caller = trial["w"]
    _, b, c = bank["homes"]
    landmarks = {b: "B", c: "C"}
    complete = Counter()
    reports = []
    for admission, shot in enumerate(trial["flights"], 1):
        def track(key):
            return reader["flight"](caller, shot[key], bank["roster"], bank["collector"])

        path = track("fresh")
        assert track("plain") == [(u, v, 0) for u, v, tag in path]
        assert track("swapped") == [(u, v, reader["swap"](tag)) for u, v, tag in path]
        assert [(u, v) for u, v, tag in track("live")] == [(u, v) for u, v, tag in path]
        clocks = {v: shot["clock"][str(v)][0] for v in (b, c, caller)}
        visits = []
        for u, v, tag in path:
            if v not in clocks:
                continue
            clocks[v] += 1
            if v in landmarks:
                door = bank["roster"][str(v)]["incoming"].index(u)
                visits.append((landmarks[v], door, clocks[v]))
            elif v == caller:
                complete[admission] += 1
                if visits:
                    reports.append((admission, clocks[v] - 1, clocks[v], visits))
                visits = []
    return complete, reports


def common_impact_constraints(reports):
    # Names in one group must have the same optical radius times transverse sine.
    groups = [{(name, door)} for name in ("B", "C") for door in range(3)]
    for _, _, _, visits in reports:
        joined = {(name, door) for name, door, tick in visits}
        touched = [group for group in groups if group & joined]
        groups = [group for group in groups if group not in touched]
        groups.append(joined.union(*touched))
    return groups


def main():
    reader = run_path(str(Path(__file__).resolve().parents[1] / "read.py"))
    bank = reader["load"]("radar.json.gz")
    near, reports = excursions(bank, "02", reader)
    far, control = excursions(bank, "01", reader)
    assert len(near) == 17 and len(far) == 13 and not control
    assert reports == [
        (2, 7, 8, [("B", 2, 8), ("B", 1, 9)]),
        (6, 13, 14, [("B", 1, 10), ("C", 0, 8), ("C", 1, 9), ("C", 2, 10), ("B", 0, 11)]),
        (16, 26, 27, [("B", 1, 15), ("B", 2, 16), ("C", 0, 15), ("C", 2, 16), ("B", 0, 17)]),
    ]
    groups = common_impact_constraints(reports[:2])
    assert len(groups) == 1
    assert common_impact_constraints(reports) == groups
    # Illustrative nuisance calibrations. They fit only the bearing equations.
    radius = {"B": 1, "C": 2}
    for lapse in ({"B": 1, "C": 1}, {"B": 1, "C": Fraction(5, 4)}):
        impact = Fraction(1, 2)
        sine = {name: impact * rate / radius[name] for name, rate in lapse.items()}
        assert all(0 < value <= 1 for value in sine.values())
        for _, _, _, visits in reports:
            assert {radius[name] * sine[name] / lapse[name] for name, _, _ in visits} == {impact}
    for admission, before, after, visits in reports:
        print(admission, f"{before}->{after}", " ".join(f"{name}{door}@{tick}" for name, door, tick in visits))
    print("All six incoming-door impact readings are tied before testing admission 16.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    main()
