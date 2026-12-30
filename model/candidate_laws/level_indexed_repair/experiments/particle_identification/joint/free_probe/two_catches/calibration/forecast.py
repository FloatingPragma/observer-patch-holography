"""Predict the ordered path before reading any seven-dose flight."""

import gzip
import hashlib
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
p = run_path(str(HERE / "common.py"))
lab = p["lab"]
C, L = p["C"], p["L"]
chart, working = lab["chart"], lab["working"]


def opening(surveys, sites):
    state = {}
    for u in sites:
        word = bytes.fromhex(surveys[u % 2][str(u)])
        n = sum(k < 3 for k in word)
        assert n in (1, 2) and all(k < 3 for k in word[:n])
        assert all(k >= 3 for k in word[n:])
        assert list(word[:n]) == [(word[0] + j) % 3 for j in range(n)]
        state[u] = (n - 1, word[0])
    return state


def end(words, source):
    # Working contacts keep one. A single unit caught at a vacancy has
    # exactly one excess incoming payment, allowing for a grant at source.
    catches = []
    collectors = []
    if not words:
        return source
    for local, hexadecimal in words.items():
        u = int(local)
        book = bytes.fromhex(hexadecimal)
        balance = int(u == source) + sum(1 if v >= 3 else -1 for v in book)
        assert balance in (0, 1)
        if balance:
            catches.append(u)
        for k in book:
            if k < 3 and not working(chart(u)[k]):
                collectors.append(chart(u)[k])
    (result,) = catches + collectors
    return result


def path(reference, stages, granted):
    occupied = set(granted)
    advanced = {}
    for stage in stages:
        for site, hexadecimal in stage.items():
            u = int(site)
            occupied.add(u)
            issue = next(
                (k for k in reversed(bytes.fromhex(hexadecimal)) if k < 3), None
            )
            if issue is not None:
                advanced[u] = (issue + 1) % 3
    u = L
    result = [u]
    while working(u):
        state = reference.get(u)
        if u not in occupied and state is None:
            return None
        if u not in occupied and state[0] == 0:
            break
        if u in advanced:
            next_door = advanced[u]
        elif state is None:
            return None
        else:
            next_door = state[1]
        advanced[u] = (next_door + 1) % 3
        u = chart(u)[next_door]
        result.append(u)
        if len(result) > 10000:
            raise AssertionError("A predicted flight failed to settle.")
    return result


def predict(mode, six, survey, sites):
    initial = opening(survey, sites)
    answer = {}
    for name in p["menus"](7):
        distinct = set()
        naive = []
        tracks = []
        for index in sorted(set(name)):
            background = name.replace(index, "", 1)
            early, (launch, separate) = six[background]
            u = p["inlets"][int(index)]
            flight = separate[str(u)]
            stop = end(flight, u)
            estimate = end(separate[str(L)], L)
            naive.append(estimate)
            if working(stop) and working(estimate) and stop != estimate:
                distinct.add(estimate)
            starters = {p["inlets"][int(i)] for i in name} | {C}
            track = path(initial, [early, launch, flight], starters)
            if track is not None:
                tracks.append(track)
        assert len(distinct) <= 1
        if tracks:
            assert all(v == tracks[0] for v in tracks)
            if distinct:
                assert tracks[0][-1] in distinct
        answer[name] = [
            next(iter(distinct), None),
            naive[0],
            tracks[0] if tracks else None,
        ]
    assert len(answer) == 330
    print(
        mode,
        "distinct",
        sum(a is not None for a, b, c in answer.values()),
        "full",
        sum(c is not None for a, b, c in answer.values()),
    )
    return answer


def main(record):
    six = p["load"](HERE / "six.json.gz")
    survey = p["load"](HERE / "survey.json.gz")
    sites = run_path(str(HERE / "survey.py"))["sites"]()
    assert survey.keys() == six.keys() and len(six) == 4
    result = {
        mode: predict(mode, rows, survey[mode], sites) for mode, rows in six.items()
    }
    raw = p["compressed"](result)
    path = HERE / "forecast.json.gz"
    if record:
        with path.open("xb") as f:
            f.write(raw)
    data = path.read_bytes()
    assert gzip.decompress(data) == gzip.decompress(raw)
    print(hashlib.sha256(data).hexdigest(), path.name)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record once.")
    main(bool(sys.argv[1:]))
