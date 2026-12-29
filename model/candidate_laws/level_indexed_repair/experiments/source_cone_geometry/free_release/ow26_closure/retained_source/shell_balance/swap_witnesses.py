"""Find equal B/C contact depths and compare the witnesses' actual source-swap books."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
lab = run_path(str(HERE / "crossing.py"))
load = lab["load"]


def measured_depths(start, graph):
    """An unmeasured home at depth d could first supply a new edge at d+1."""
    seen, layer = {start: 0}, {start}
    depth = 0
    first_unknown = None
    while layer:
        if first_unknown is None and layer - graph.keys():
            first_unknown = depth
        layer = {v for h in layer for v in graph.get(h, ())} - seen.keys()
        depth += 1
        seen.update(dict.fromkeys(layer, depth))
    return seen, depth if first_unknown is None else first_unknown + 1


def sealed_prefix(seals, roster, arm, caller, count, home):
    row = seals["arms"][arm][f"{caller}/{count}"]
    tape = bytes.fromhex(row["words"][str(home)])
    stop = next(i for i, byte in enumerate(tape) if (byte >> 3) & 16)
    for marker in tape[stop:]:
        assert (marker >> 3) & 16 and 3 <= marker % 8 < 6
        payer = roster[str(home)]["incoming"][marker % 8 - 3]
        assert any(
            word >> 3 == marker >> 3
            and word % 8 < 3
            and seals["marker_ports"][str(payer)][word % 8] == home
            for word in bytes.fromhex(row["markers"][str(payer)])
        )
    return tape[:stop].hex()


def check():
    survey = load("books.json.gz")
    forecast = load("forecast.json.gz")
    # station checks both purchase sizes and the issue/receipt pair on each door.
    graph = {
        int(h): lab["station"](forecast, int(h))[1] for h in forecast["calibration"]
    }
    assert len(graph) == 319 and not forecast["collectors"]
    a, b, c = survey["homes"]
    assert a == 7 and b == 25
    outer = survey["layers"][-1]
    assert len(outer) == 21
    witnesses = {}
    for h in outer:
        depths, certified_through = measured_depths(h, graph)
        assert depths[2] == 6
        assert max(depths[2], depths[b], depths[c]) <= certified_through
        if depths[b] == depths[c]:
            witnesses[h] = depths[b]

    near, far = c + 107, c - 5
    assert (witnesses[near], witnesses[far]) == (5, 7)
    seals = load("sealed.json.gz")
    schedules = [
        (forecast["selected"][0], load("address.json.gz"), (0, 9, 12, 18, 23)),
        (
            load("crossing-forecast.json.gz")["selected"][0],
            load("crossing.json.gz"),
            (17, 18),
        ),
    ]
    assert schedules[0][0][0] != schedules[1][0][0]
    report = {}
    for (caller, dose), archive, marks in schedules:
        changed = {}
        for h in witnesses:
            samples = {}
            for arm in ("01", "02"):
                (trial,) = archive[arm]
                assert len(trial["pulses"]) == dose and trial["collected"] == 0
                samples[arm] = [shot.get(str(h), "") for shot in trial["pulses"]]
                for mark in marks:
                    assert "".join(samples[arm][:mark]) == sealed_prefix(
                        seals, survey["rosters"], arm, caller, mark, h
                    )
            changed[h] = {
                j: (x, y)
                for j, (x, y) in enumerate(
                    zip(samples["01"], samples["02"], strict=True), 1
                )
                if x != y
            }
        assert all(not changed[h] for h, d in witnesses.items() if d == 5)
        report[dose] = changed
        print(
            f"Caller {caller}: {dose} admissions; A+B/A+C local changes at equal-depth witnesses"
        )
        for h, d in witnesses.items():
            print(f"  {h} ({d} contacts): {changed[h]}")
    assert report[23][far] == {12: ("", "05020300"), 16: ("05020300", "")}
    assert report[18][far] == {18: ("", "05020300")}
    assert (
        sum(d == 5 for d in witnesses.values()) == 2
        and sum(d == 7 for d in witnesses.values()) == 6
    )
    print(
        "Both five-contact witnesses tie. These are paid contact depths and local words; an optical length, angle or release acceleration requires separate calibration."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
