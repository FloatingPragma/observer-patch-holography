"""Decode matched tickets and reconstruct first-pair authors independently of the simulator."""

import argparse
from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
reader = runpy.run_path(str(HERE.parents[2] / "read.py"))
follow, read, join = reader["follow"], reader["read"], reader["append_books"]


def step(words, roster, prior, masks, pages):
    path, views = follow(words, roster, prior)
    indices = Counter()
    payloads = {int(u): bytes.fromhex(code) for u, code in words.items()}
    for payer, receiver in zip(path, path[1:]):
        i, j = indices[payer], indices[receiver]
        sent, got = views[payer][i], views[receiver][j]
        payload = masks[payer]
        assert payloads[payer][i] // 8 == payloads[receiver][j] // 8 == payload
        assert sent[4] == got[4]
        combined = masks[receiver] | payload
        if combined != masks[receiver] and combined.bit_count() == 2:
            pair = tuple(i for i in range(5) if combined & (1 << i))
            assert pair not in pages[receiver]
            pages[receiver][pair] = (receiver, got[3])
        masks[receiver] = combined
        for k, v in pages[payer].items():
            pages[receiver].setdefault(k, v)
        indices[payer] += 1
        indices[receiver] += 1
    return path, views


def originals(pages, u):
    return [[*k, *v] for k, v in sorted(pages[u].items())]


def audit():
    raw = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    report = {}
    for priority, group in raw.items():
        roster, rows = group["roster"], group["exposures"]
        terminal_words = defaultdict(set)
        out = {}
        for key, shot in rows.items():
            label, arm = key.split("/")
            tags = {"ordered": (2, 4), "swapped": (4, 2), "same": (2, 2)}[label]
            masks = defaultdict(int, {4159: 1, 4154: tags[0], 4156: tags[1]})
            pages = defaultdict(dict)
            first, second = (4154, 4156) if arm == "B" else (4156, 4154)
            early, _ = step(shot["primer"], roster, {}, masks, pages)
            assert early == [first, 4159]
            late, joined = step(shot["science"], roster, shot["primer"], masks, pages)
            assert late == [second, 4159, 4156, 4147]
            assert joined[4147] == [(True, 4156, 1, 1, (4156, 2, 1))]
            assert originals(pages, 4147) == shot["at4147"]
            initial = join(shot["primer"], shot["science"])
            last, carried = step(shot["delivery"], roster, initial, masks, pages)
            assert last == [4147, 4684]
            assert carried[4684] == [(True, 4147, 1, 1, (4147, 2, 1))]
            assert originals(pages, 4684) == shot["at4684"]
            terminal_words[label].add(
                (shot["science"]["4147"], shot["delivery"]["4684"])
            )
            initial = join(initial, shot["delivery"])
            paid = {}
            for setting, task in shot["tests"].items():
                edges, view = read(task, roster, initial)
                paid[setting] = int(bool(edges))
                assert edges == Counter({(4684, 4687): 1} if paid[setting] else {})
                if paid[setting]:
                    assert view[4687][0][:4] == (True, 4684, 1, 1)
            selected = [0, 1, 4159, 1] in shot["at4684"]
            assert shot["choice"] == (4684 if selected else 4141)
            assert paid == {"fund": 1, "park": 0, "selected": int(selected)}
            assert selected == ((label, arm) in (("ordered", "B"), ("swapped", "C")))
            if label == "same":
                assert all(
                    originals(pages, u) == [[0, 1, u, 1]]
                    for u in (4159, 4156, 4147, 4684)
                )
            out[key] = dict(
                maskAt4684=masks[4684],
                originalAt4684=shot["at4684"][0],
                selectedTaskAt4687=paid["selected"],
            )
        assert len(rows) == 6 and all(len(v) == 1 for v in terminal_words.values())
        report[priority] = out
    assert report["standard"] == report["reversed"]
    return report["standard"]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Verification requires assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    result = json.dumps(audit(), sort_keys=True, indent=2) + "\n"
    path = HERE / "readings.json"
    if args.record:
        with path.open("x") as out:
            out.write(result)
    assert path.read_text() == result
    print(
        "All signed originals, alias controls and terminal task tickets reproduced from the paid histories."
    )
