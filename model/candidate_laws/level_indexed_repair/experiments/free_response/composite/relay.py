"""Two paid returns at an ordinary junction, with native reader credits."""

import gzip
from itertools import combinations_with_replacement
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
cross = runpy.run_path(str(HERE / "cross.py"))
contacts = cross["contacts"]
ARCHIVE = HERE / "relay.json.gz"
SURVEY = HERE / "unfixed.json.gz"
STAGGERED = HERE / "staggered.json.gz"


def others(u, last):
    doors = contacts(u)
    at = doors.index(last)
    return doors[(at + 1) % 3], doors[(at + 2) % 3]


def stations(old, paths):
    edges = old.copy()
    # Make the common arm and the neutral arm each spend eight extra tickets.
    for path in paths[:2]:
        home = path[-1]
        a, b = others(home, edges[home])
        first, second = others(a, home)
        assert not {a, b, first, second}.intersection(edges)
        edges.update({home: a, a: first, first: a, second: a, b: home})
    junction = paths[2][-2]
    one, two = others(junction, edges[junction])
    assert {one, two} == {paths[2][-1], paths[3][-1]}
    edges[junction] = one
    for donor in (one, two):
        for leaf in others(donor, junction):
            edges[leaf] = donor
    assert all(cross["lab"]["study"]["working"](u) and v in contacts(u)
               for u, v in edges.items())
    return edges


def readers(names, paths):
    p, d, k, v = (names[i] for i in (32676930, 32676953, 32674341, 32674355))
    return [(path[-1], reader) for path in paths[2:] for reader in (d, k, v)] + [(p, paths[2][-2])]


def staggered(base, ids, targets, echo, roster):
    """Release the second unit immediately after the first new issue."""
    rows = []
    for x in targets:
        before = base.words(ids[x]).size
        first = echo["grant"](base, ids, [x])
        assert echo["through"](first, ids[x], before + 1)
        words = first.words(ids[x])
        assert len(words) == before + 1 and words[-1] < 3
        for y in targets:
            trial = echo["grant"](first, ids, [y]).advance()
            assert trial.settled
            rows.append(echo["engine"]["reports"](trial, ids, roster))
    return rows


def collect(width, survey, delayed=False):
    echo = runpy.run_path(str(HERE / "echo.py"))
    engine = echo["engine"]
    data, rosters = {}, [{}, {}]
    for key, names, old, paths in cross["mounts"]():
        b, u, d = (names[i] for i in (32674360, 32674367, 32676953))
        edges = stations(old, paths)
        raw, layouts = cross["screens"](echo["law"], edges, width)
        for priority, roster in enumerate(rosters):
            screen = layouts[priority]
            rows = data[f"{key}/{priority}"] = []
            for prep in (u, b):
                cases = {}
                for i, pair in enumerate(readers(names, paths)):
                    cold, ids = engine["opening"](screen, raw, names, edges, {b}, pair=pair)
                    base = echo["grant"](cold, ids, [prep]).advance()
                    assert base.settled
                    if delayed:
                        cases = staggered(base, ids, sorted(set(edges) - {d}), echo, roster)
                        break
                    if survey:
                        trials = combinations_with_replacement(sorted(set(edges) - {d}), 2)
                        cases = []
                        for pair_grants in trials:
                            launch = echo["grant"](base, ids, pair_grants).advance()
                            assert launch.settled
                            cases.append(engine["reports"](launch, ids, roster))
                        break
                    donors = sorted(set(edges) - {d}) if i == 0 else [path[-1] for path in paths[1:]]
                    for y in donors:
                        launch = echo["grant"](base, ids, [paths[0][-1], y]).advance()
                        assert launch.settled
                        books, a, other, grants = echo["report"](launch, ids, roster)
                        row = cases.setdefault(y, [books, grants, []])
                        assert row[:2] == [books, grants]
                        row[2].append((a, other))
                rows.append(cases)
    return dict(rosters=rosters, data=data)


if __name__ == "__main__":
    args = [arg for arg in sys.argv[1:] if arg != "--record"]
    if not __debug__ or args not in ([], ["--survey"], ["--staggered"]):
        raise SystemExit("Enable assertions. Use --record only for a new archive.")
    survey, delayed = "--survey" in args, "--staggered" in args
    archive = STAGGERED if delayed else SURVEY if survey else ARCHIVE
    data = collect(4, survey, delayed)
    assert len(data["data"]) == 6 and data == collect(7, survey, delayed)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if "--record" in sys.argv:
        with archive.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("Ordinary returns and their controls reproduced at both collar widths.")
