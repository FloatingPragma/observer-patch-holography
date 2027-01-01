"""Do any mixtures of the eight archived preparations hide the setting from P?"""

from collections import Counter
from itertools import groupby
from pathlib import Path
from runpy import run_path

C = run_path(str(Path(__file__).with_name("check.py")))


def check(lab):
    p, h, _, _, _, f, _ = lab["sites"]
    incoming = lab["chart"][str(p)][1]
    ref, bit = 3 + incoming.index(h), 3 + incoming.index(f)
    answers = {}
    prefixes = {}
    for key, run in lab["runs"].items():
        g, early, n = map(int, key)
        words = bytes.fromhex(run["words"][str(p)])
        groups = [
            bytes(row) for send, row in groupby(words, lambda op: op < 3) if not send
        ]
        assert len(groups) >= 68 and all(r.count(ref) == 1 for r in groups[:68])
        b = bytes(int(bit in group) for group in groups[:68])
        prefix = b[8:24]
        assert prefixes.setdefault(g, prefix) == prefix
        answers[g, early, n] = prefix, b[64:68]
    assert len(set(prefixes.values())) == len(prefixes) == 8
    for n in (0, 1):
        pairs = [
            (a, b)
            for a in range(8)
            for b in range(8)
            if answers[a, 0, n] == answers[b, 1, n]
        ]
        assert pairs == [(i, i) for i in range(8) if (i + n) % 2]
    # Equal weight on the eight inputs attains the minimax value on these two strips.
    for n in (0, 1):
        late, early = [Counter(answers[g, e, n] for g in range(8)) for e in (0, 1)]
        assert (late & early).total() == 4
    print(
        p,
        "8 distinct prefixes, 4 common outcomes per command, disjoint sets of matching openings",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for lab in C["archive"](C["HERE"].parent, C["R"]["DIGEST"]):
        check(lab)
