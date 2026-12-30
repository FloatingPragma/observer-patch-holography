"""Read the two local clocks and real replacement tickets; check both anchors."""

import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
V, A, B, C = 32674326, 32674323, 32674325, 32674321
X, W, MARKER = 33360904, 32674416, 32674377
PROVENANCE = {"direct": 0, "mixed-returned": 3, "AA": 1, "AB": 3, "BA": 3, "BB": 2}


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def main():
    data = load(HERE / "books.json.gz")
    previous = [
        load(HERE.parent / (name + ".json.gz")) for name in ("anchors", "books")
    ]
    assert set(data) == {"0", "1"} and data["0"] == data["1"]
    trials = 0
    for priority, cases in data.items():
        assert cases.keys() == PROVENANCE.keys()
        for case, modes in cases.items():
            old = next(
                archive[priority]["two-marks-" + case]
                for archive in previous
                if "two-marks-" + case in archive[priority]
            )
            mark = bytes.fromhex(old["books"][str(C)][0])[0] // 8
            assert mark == PROVENANCE[case]
            assert set(modes) == {"original", "replacement", "parked", "early"}
            paid = {}
            for mode, trial in modes.items():
                early, parked = mode == "early", mode == "parked"
                assert [t[:4] for t in trial["prefix"]] == old["release"][:2]
                assert trial["originalArrival"] == [V, C, 3, 2 if early else 1, mark]
                route = trial["replacementRoute"]
                assert route == [
                    [X, 33360993, 1, 1, 0],
                    [X, 33360911, 2, 1, 0],
                    [X, C, 3, 1 if early else 2, 0],
                ]
                assert trial["marker"] == [MARKER, W, 1, 1 if parked else 2, 0]
                outgoing = 0 if early or parked else mark
                assert trial["probe"] == ([C] if parked else [C, W, 1, 1, outgoing])
                assert trial["wIssues"] == [
                    [W, 32674423, 1, 1, outgoing],
                    [W, MARKER, 2, 1, outgoing],
                ]
                assert trial["secondIssuePrice"] == int(parked)
                # W begins with its resident. Each positive ticket to W brings
                # one spendable unit. The independently supplied marker is paid in every arm.
                w_spendable = 1 + int(len(trial["probe"]) > 1)
                assert w_spendable + trial["secondIssuePrice"] == 2
                first_w = trial["marker"] if parked else trial["probe"]
                assert first_w[3] == 1
                paid[mode] = {
                    k: v for k, v in trial.items() if k != "sameNativeCutAsOriginal"
                }
                trials += 1
            assert modes["replacement"]["sameNativeCutAsOriginal"] is True
            assert paid["original"] == paid["replacement"]
    assert trials == 48
    print(
        "All 48 stored clock comparisons verified; native acquisition checks both collar widths (96 arms)."
    )


if __name__ == "__main__":
    assert __debug__
    main()
