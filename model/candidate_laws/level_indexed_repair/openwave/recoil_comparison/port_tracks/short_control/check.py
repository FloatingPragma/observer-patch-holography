"""Cold reconstruction of the compact tickets, angular words and work controls."""

import argparse
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
reader = runpy.run_path(str(HERE.parent / "read.py"))
GUIDES = {"A": [4129, 4134, 4133, 4156, 4147], "B": [4156, 4159, 4156, 4147]}
END, WITNESS = 4147, 4684


def check():
    archive = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    report = {}
    for order, data in archive.items():
        roster = data["roster"]
        trials = data["trials"]
        rows = {}
        for mark in (0, 1):
            panel_words = []
            for name, guide in GUIDES.items():
                shot = trials[f"{name}/{mark}"]
                assert shot["openingResidents"] == 10198
                path, views = reader["follow"](shot["flight"], roster)
                assert path == guide
                turns = [a == c for a, c in zip(path[:-2], path[2:], strict=True)]
                assert turns == ([False] * 3 if name == "A" else [True, False])
                assert all(-1 not in roster[str(u)][1] for u in path)
                assert views[END][0] == (True, 4156, 1, 1, (4156, 2, 1))
                task = reader["task"](
                    shot["tasks"], shot["flight"], roster, END, WITNESS, True
                )
                assert task[WITNESS][0] == (True, END, 1, 1, (END, 2, 1))
                word = shot["flight"][str(END)]
                payment = shot["tasks"]["1"][str(END)]
                receipt = shot["tasks"]["1"][str(WITNESS)]
                assert [int(x, 16) >> 3 for x in (word, payment, receipt)] == [
                    2 * mark
                ] * 3
                panel_words.append([word, payment, receipt])
                if mark:
                    rows[name] = dict(
                        payments=len(path) - 1,
                        different=turns.count(False),
                        returns=turns.count(True),
                        endReceiptCredit=views[END][0][3],
                        witnessReceiptCredit=task[WITNESS][0][3],
                        compactWords=panel_words[-1],
                    )
            assert panel_words[0] == panel_words[1]
        for mode in ("dark", "direct"):
            shot = trials[mode]
            assert not shot["flight"]
            reader["task"](shot["tasks"], {}, roster, END, WITNESS, mode == "direct")
        report[order] = rows
    return dict(catcher=END, witness=WITNESS, routes=GUIDES, byPriority=report)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    result = json.dumps(check(), indent=2, sort_keys=True) + "\n"
    path = HERE / "readings.json"
    if args.record:
        with path.open("x") as file:
            file.write(result)
    assert path.read_text() == result
    print(result, end="")
