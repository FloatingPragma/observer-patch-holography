"""Repeat the phase comparison with the six unused stripe tables."""

from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
PAIR = run_path(str(HERE / "phase_pair.py"))
LAB = PAIR["LAB"]
FILE = HERE / "phase_tables.json.gz"
ARMED = [s for s in PAIR["CASES"] if "-" not in s]


def acquire():
    from copy import deepcopy

    runner = run_path(str(HERE / "acquire.py"))
    mount = run_path(str(HERE.parents[4] / "openRSI/commands/mark_native.py"))["mount"]
    pay = runner["SP"]["ACQ"]["PAY"]
    rows = []
    for level in (202, 5):
        _, _, rings, chart, sites = LAB["layout"](level)
        for j, table in enumerate(LAB["designs"](6), 1):
            if j == 3:
                continue
            base, nodes, _ = runner["prepare"](
                level, False, chart, sites, rings, "---", table
            )
            copies = {}
            for pair, (a, b) in PAIR["readers"](rings).items():
                op, at = mount(base.a, nodes, (b, b, a, b, a), base.a.priority)
                first = type(base)(op)
                for setting in ARMED:
                    bank = deepcopy(first)
                    for u, v in LAB["LAB"]["opening"](rings, setting):
                        ticket = pay(bank, at[u])
                        assert ticket and tuple(map(int, ticket[:2])) == (u, v)
                    bank.advance(reverse=False)
                    assert bank.settled
                    pages = {u: bank.words(i).tobytes() for u, i in at.items()}
                    digest = PAIR["checksum"](pages)
                    assert copies.setdefault(setting, digest) == digest
                    # All three instruments have the same payment books.
                    panel = (
                        {str(u): pages[u].hex() for u in sorted(set().union(*rings))}
                        if pair == "LM"
                        else {}
                    )
                    data = bank.front[1, : int(bank.credit[at[b]])].tolist()
                    rows.append([level, j, pair, setting, digest, panel, data])
            print(level, j, len(rows), flush=True)
    return json.dumps(rows, separators=(",", ":")).encode()


DIGEST = "199149bf36a4cf9e1da928a2085430e67ee068e85baa6f9ee4669c69542148e5"


def check():
    from gzip import decompress

    raw = decompress(FILE.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    rows = iter(json.loads(raw))
    for level in (202, 5):
        rings = LAB["layout"](level)[2]
        for i in (1, 2, 4, 5, 6, 7):
            data = {}
            delayed = 0
            counts = []
            for p, (a, b) in PAIR["readers"](rings).items():
                score = [0, 0, 0]
                for s in ARMED:
                    lev, j, key, trial, digest, panel, report = next(rows)
                    assert (lev, j, key, trial) == (level, i, p, s)
                    if p == "LM":
                        w = {int(u): bytes.fromhex(x) for u, x in panel.items()}
                        assert set(w) == set().union(*rings)
                        data[s] = digest, w
                        free = PAIR["free_pages"](w, rings, s)
                        for mode, ring in zip(s, rings, strict=True):
                            word = PAIR["work"](free[ring[0]])
                            want = ((1, 1, 2, 2) if mode == "f" else (2, 2, 1, 1)) * 2
                            assert word[:7] == want[:7]
                            delayed += word != want
                    h, w = data[s]
                    assert digest == h
                    marks = PAIR["front_ok"](w[b], report)
                    leaps = PAIR["leaps"](marks, p)
                    q = PAIR["predict"](PAIR["signs"](s))[p]
                    score[0] += leaps[0] == q
                    score[1] += leaps[1] == 6 - q
                    score[2] += leaps[:2] == (q, 6 - q)
                    if p == "LM":
                        base = 3 * (s[1] == "f") + (s[0] != s[1])
                        assert (marks[3], marks[4], marks[8]) == (
                            int(s[0] == "f"),
                            base,
                            base + 6,
                        )
                    if p == "RM":
                        assert (marks[4] == 4) == (s[2] == "f")
                counts.append(score)
            assert delayed == 4 * (level == 5 and i == 6)
            lm, rm, lr = counts
            assert lm == ([8] * 3 if i < 3 else [6] * 3)
            assert rm == ([8] * 3 if i < 3 else [4, 4 + int(level == 5 and i == 6), 4])
            x = {1: 7, 2: 5, 4: 2, 5: 2, 6: 4, 7: 4}[i]
            assert lr == [x, x + 1, x]
            print(level, i, "first, next, both for LM, RM, LR", counts)
    assert next(rows, None) is None


if __name__ == "__main__":
    PAIR["replay"]("phase_tables.py", FILE, DIGEST, acquire, check)
