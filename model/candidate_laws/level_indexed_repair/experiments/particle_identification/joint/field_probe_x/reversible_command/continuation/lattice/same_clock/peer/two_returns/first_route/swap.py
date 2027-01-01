"""Swap just the first two inlet priorities at H, then settle the same openings."""

from collections import Counter
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import argparse
import json

HERE = Path(__file__).resolve().parent
LAW = next(p for p in HERE.parents if (p / "service.c").is_file())
SOURCE = LAW / "experiments/tidal_shape/echo_feed"
DIGEST = {
    "books": "8b97c830ded3b51f61fe470f0c2de965682426182dfa8b0397ca81a48e17f234",
    "reserve": "1cc4a65af375ef3383d790b3bf7cf60237afe7cde651b701d6a20df4be54375b",
}


def selection(label, reader, lab, chart, run):
    sites = lab["sites"]
    p, h = sites[:2]
    if label == "books":
        return [
            (k, t)
            for _, (k, t, *_) in reader["R"]["reports"](p, h, chart, run, run["marks"])
        ]
    _, data = reader["forecast"](
        sites, chart, {int(u): w for u, w in run["words"].items()}, run["marks"][0]
    )
    return [(k, t) for k, t, *_ in data]


def view(row, chart, p, h):
    word = bytes.fromhex(row["words"][str(h)])
    order = chart[h][1]
    first = {}
    marks = row["marks"][1]
    seen = index = 0
    for j, b in enumerate(word):
        if b < 3:
            continue
        u = order[b - 3]
        seen += u == p
        first.setdefault(marks[index], (u, index + 1, seen, j))
        index += 1
    assert index == len(marks)
    return word, first


def native(a, lab, tag, app, ids, rev):
    funds, rotation, leaf = (list(map(int, tag.split("/"))) + [0])[:3]
    demand = a["trial"](app, ids, lab["sites"], funds, rotation, rev, leaf)
    return {int(k): v for k, v in demand[0].items()}, demand[1]


def replay(path):
    a = run_path(str(path / "acquire.py"))
    reader = run_path(str(path / "reserve.py"))
    f = a["F"]
    base, names, _ = f["OPT"]["DRIVE"]["mount"](5, 1, "flight", "V-first")
    pairs = {}
    for label in DIGEST:
        raw = decompress((path / (label + ".json.gz")).read_bytes())
        assert sha256(raw).hexdigest() == DIGEST[label]
        lab = json.loads(raw)[1]
        sites = lab["sites"]
        p, h, *_ = sites
        assert (p, h) == (1728332, 1728345)
        y = sites[-1]
        chart = {int(k): v for k, v in lab["chart"].items()}
        app, ids = f["REG"]["register"](base, names, readers=(y, h))
        priority = app.priority.copy()
        assert chart[h][1] == [1728322, p, 1728350]
        assert list(priority[ids[h]]) == [ids[v] for v in chart[h][1]]
        priority[ids[h], [0, 1]] = priority[ids[h], [1, 0]]
        alt = replace(app, priority=priority)
        counts = Counter()
        for tag, row in lab["runs"].items():
            nextchart, out = native(a, lab, tag, alt, ids, False)
            assert (nextchart, out) == native(a, lab, tag, alt, ids, True)
            assert nextchart[h][1] == [p, 1728322, 1728350]
            assert row["loss"] == out["loss"] and row["marks"][0] == out["marks"][0]
            assert set(row["words"]) == set(out["words"])
            assert all(
                v == out["words"][s] for s, v in row["words"].items() if s != str(h)
            )
            word, prior = view(row, chart, p, h)
            newword, later = view(out, nextchart, p, h)
            witnesses = []
            for k, t in selection(label, reader, lab, chart, row):
                via, i, m, j = prior[k]
                current, r, n, g = later[k]
                assert current == p
                if via != p:
                    assert via == 1728322 and (r, g) == (i, j)
                    assert word[j : j + 2] == newword[g : g + 2] == bytes([3, 4])
                    witnesses.append([k, t, i, m, n])
                counts[via == p, m - t, n - t] += 1
            pairs[label + "/" + tag] = [
                out["words"][str(h)],
                out["marks"][1],
                witnesses,
            ]
        expected = (96, 15, 6) if label == "books" else (112, 28, 5)
        assert counts == dict(
            zip(((True, 3, 3), (True, 4, 4), (False, 3, 4)), expected, strict=True)
        )
        print(label, counts, flush=True)
    return pairs


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=SOURCE)
    parser.add_argument("--record", action="store_true")
    options = parser.parse_args()
    result = replay(options.source)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "swapped.json.gz"
    if options.record:
        with target.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(target.read_bytes()) == raw
    print(sha256(raw).hexdigest())
