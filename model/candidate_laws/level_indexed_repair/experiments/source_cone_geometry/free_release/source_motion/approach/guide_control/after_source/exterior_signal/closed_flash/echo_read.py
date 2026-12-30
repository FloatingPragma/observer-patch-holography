"""Recover the receiver's elapsed pilot marks independently of the extra contact count."""

from bisect import bisect_left
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BEAM = run_path(str(HERE / "read.py"))
load, opt = BEAM["load"], BEAM["opt"]


def check(box, survey, late):
    graph = box["roster"]
    ring = box["ring"]
    for mode, panel in box["trials"].items():
        prior = dict(panel["drive_prior"])
        path, _ = BEAM["follow"](ring[0], panel["drive"], prior, graph)
        assert path == (ring if mode == "ring" else [ring[0], ring[1], ring[0]])
        if late:
            for label, preps in panel["preparation"].items():
                registered = survey["trials"][mode]["cases"][f"near/single/{label}"]
                assert [(stop, words) for _, stop, words in registered[:3]] == [
                    (stop, words) for stop, words in preps
                ]
        seen = {}
        for key, row in panel["rows"].items():
            label, mark, go = key.split("/")
            mark = int(mark)
            events, tickets, _ = opt["books"](row["prior"], row["words"], graph)
            motors = {u for u in tickets if u[0] == 15}
            ticks = sorted(tickets[u] for u in motors if tickets[u][0] == 12)
            assert len(motors) == 69 and len(ticks) == 23
            science = opt["ordinary"](12, tickets, motors)
            assert len(motors) + len(science) == len(tickets)
            if go == "0":
                assert not science
                continue
            start, arrive = science[0][0], science[-1][1]
            assert science[0][1][0] == ring[2] and bisect_left(ticks, start) == mark
            assert all(
                x[0] == y[0] and x[1] < y[1]
                for (_, x), (y, _) in zip(science, science[1:])
            )
            paid = [12] + [y[0] for _, y in science]
            assert 15 not in paid
            if arrive[0] == 12:
                assert paid[-2] == ring[2] and events[arrive] % 8 == 5
                ticks_elapsed = bisect_left(ticks, arrive) - mark
                expected = 1 if late or label == "drive" else 4
                assert ticks_elapsed == expected and len(science) == (
                    2 if expected == 1 else 8
                )
            else:
                assert mode == "bypass" and not late and arrive[0] % 10**6 == 788140
                ticks_elapsed = None
            assert [len(r) - 1 for r in row["prices"]] == [1, 1]
            seen[label, mark] = paid, ticks_elapsed, events[arrive] // 8
        for label in ("quiet", "drive"):
            assert seen[label, 3] == seen[label, 7]
        if mode == "ring":
            quiet, drive = (seen[label, 3] for label in ("quiet", "drive"))
            assert quiet[-1] == 5 and drive[-1] == 15
            if late:
                assert quiet[:2] == drive[:2]
        print(
            "after three earlier probes" if late else "first probe",
            mode,
            {
                k: (len(v[0]) - 1, v[0][-1] % 10**6, v[1], v[2])
                for k, v in seen.items()
                if k[1] == 3
            },
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    surveys = load(HERE / "books.json.gz")
    for late in (False, True):
        path = HERE / ("late.json.gz" if late else "echo.json.gz")
        for width, box in load(path).items():
            check(box, surveys[width], late)
