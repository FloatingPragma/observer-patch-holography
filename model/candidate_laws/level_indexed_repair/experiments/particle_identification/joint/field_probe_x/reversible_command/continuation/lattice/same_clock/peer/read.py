"""Read the two registered books and independently match the actual payments."""

from gzip import decompress
from hashlib import sha256
from itertools import accumulate
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T, A, D, E = (
    run_path(str(HERE / (n + ".py")))
    for n in ("trials", "answers", "detection", "enclosures")
)
N, W, P, Z = T["LAB"]["CREW"]
DIGEST = "e93998587941c86756916adc200d1e20c07f5b7f5c91061653982b18721d5313"


def read(name, digest):
    raw = decompress((HERE / name).read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def match(front, ledger):
    # Both readers enter with one receipt from the guide. The next payment is W→N.
    # Only N pays W. Any W mark returned to N via P or Z must first pass N.
    seen = {N: [1], W: [0]}
    for u, v, _, _, _, c in ledger:
        if v == N:
            seen[N].append(len(seen[W]) if u == W else seen[N][-1])
        if v == W:
            assert u == N
            seen[W].append(len(seen[N]))
        if v in seen:
            assert len(seen[v]) == c
    for site in (W, N):
        assert list(accumulate(front[str(site)])) == seen[site]


def check():
    data = read("marks.json.gz", DIGEST)
    assert data["5/1"] == data["6/-1"]
    summary = {}
    for label, panel in data.items():
        for name, _, row, answers in T["tours"](label):
            truth = [T["R"]["reading"](s) for s, _ in answers]
            ww, pw = (bytes.fromhex(row["words"][str(v)]) for v in (W, P))
            assert ww[:3] == bytes((0, 5, 1))
            base = tuple(accumulate(panel[name]["base"][str(W)]))[2:]
            fifth = set()
            for arm, windows in T["SETS"][name].items():
                front = panel[name][arm]
                marks = tuple(accumulate(front[str(W)]))[2:]
                flags = D["flags"](marks)
                assert not D["opening_flags"](marks)
                predicted = A["check"](marks, truth)
                both, asked = A["joint"](marks, ww[3:], pw)
                assert both == truth
                # Reveal the selected edits and peer ledger only to the scorer.
                ledger, _ = T["change"](row["tickets"], windows)
                match(front, ledger)
                assert front[str(N)] == panel[name]["base"][str(N)]
                assert (
                    tuple(
                        i
                        for i, (x, y) in enumerate(zip(marks, base, strict=True), 1)
                        if x != y
                    )
                    == flags
                )
                assert tuple(marks[i - 1] for i in flags) == tuple(
                    14 * k - 3 for k in windows
                )
                for i in flags:
                    m = marks[i - 1]
                    assert base[i - 1] == m - 1
                    assert marks[i : i + 4] == (m, m, m + 3, m + 4)
                    fifth.add(marks[i + 4] - m)
                if name == "later":
                    assert asked == 1440
                    A["moments"](predicted)
                    A["moments"]([b for _, b in both], 1)
                    if arm == "all":
                        assert E["check"](row["tickets"], ledger, windows) > 0
                        # Switches affect separate WP blocks. Each block closes
                        # with unchanged local counters and latest peer marks.
                        assert len(flags) == 16
                        assert len(set(flags)) == len(windows)
                else:
                    assert asked == 90
                summary[name, arm] = len(marks), len(flags), asked
            if name == "later":
                assert fifth == {5, 6}
    return summary


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    print("Marks, flags, and P comparisons on both mounts", check())
