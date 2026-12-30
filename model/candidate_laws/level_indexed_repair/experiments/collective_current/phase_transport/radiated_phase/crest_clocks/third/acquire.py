"""Buy the finite launch paths, release to settlement and keep the stations' books."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1]
LAB = run_path(str(SOURCE / "acquire.py"))
RIG = LAB["RIG"]
ARMS = {
    "blank": (),
    "first_two": (0, 1),
    "third_only": (2,),
    "three": (0, 1, 2),
    "reversed": (2, 1, 0),
}


def paths(gap):
    first, second = RIG["TRAIN"]
    shift = 3 + 3 * (gap // 2)
    return first, second, tuple((x - shift, y) for x, y in first)


def campaign():
    runs = {}
    for gap in (2, 4):
        source_paths = paths(gap)
        for reverse in (False, True):
            for delay in (0, 1):
                for label, program in ARMS.items():
                    name = f"{gap}/{int(reverse)}/{delay}/{label}"
                    runs[name] = LAB["exposure"](
                        202, 44, reverse, delay, program, source_paths
                    )
    return runs


def widened():
    rows = {}
    for radius in (52, 60):
        for reverse in (False, True):
            for label, program in ARMS.items():
                key = f"{radius}/{int(reverse)}/{label}"
                rows[key] = LAB["exposure"](202, radius, reverse, 1, program, paths(4))
    return rows


def causal(delay, gap, reverse, label, radius=44):
    source_paths = paths(gap)
    bank, coord, _ = LAB["WIDE"](radius, reverse)
    names, _, contacts = RIG["layout"](202, source_paths)
    centre = RIG["CENTRE"]
    clock = 3 + list(bank.a.priority[coord[centre]]).index(coord[contacts(centre)[1]])
    if delay:
        while clock not in bank.words(coord[centre]):
            bank.advance(limit=1, reverse=reverse)
    for phase in ARMS[label]:
        route = source_paths[phase]
        for u, v in zip(route, route[1:]):
            ticket = LAB["BASE"]["PAY"](bank, coord[u])
            assert tuple(map(int, ticket[:2])) == (names[u], names[v])
    # Take a common acquisition cut well after every enrolled event. Only local
    # order and matched payments will be available to the clock comparison.
    bank.advance(limit=68, reverse=reverse)

    def name(i):
        return -1 if i == bank.a.sink else 2 * int(bank.a.names[i // 2]) + int(i) % 2

    inside = RIG["LAB"]["discs"]["region"]["region"](names[centre] // 2, 17)
    panel = {}
    chart = {}
    for i in coord.values():
        u = name(i)
        if u // 2 in inside:
            chart[u] = [
                [name(j) for j in bank.near[i]],
                [name(j) for j in bank.priority[i]],
            ]
            panel[u] = bank.words(i).tobytes().hex()
    return chart, panel


def chronology():
    scans = {}
    roster = None
    for gap in (2, 4):
        for reverse in (False, True):
            for delay in (0, 1):
                for label in ("blank", "three"):
                    chart, panel = causal(delay, gap, reverse, label)
                    if roster is None:
                        roster = chart
                    assert chart == roster
                    scans[f"{gap}/{int(reverse)}/{delay}/{label}"] = panel
    for radius in (52, 60):
        for reverse in (False, True):
            for label in ("blank", "three"):
                chart, panel = causal(1, 4, reverse, label, radius)
                assert chart == roster
                scans[f"{radius}/4/{int(reverse)}/1/{label}"] = panel
    return dict(chart=roster, scans=scans)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates missing books.")
    for filename, experiment in (
        ("books.json.gz", campaign),
        ("clocks.json.gz", chronology),
        ("wider.json.gz", widened),
    ):
        raw = json.dumps(experiment(), sort_keys=True, separators=(",", ":")).encode()
        path = HERE / filename
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
        print(filename, "all three-crest acquisitions reproduced", flush=True)
