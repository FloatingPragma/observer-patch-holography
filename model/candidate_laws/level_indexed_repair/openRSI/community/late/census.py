"""Exhaust all remote pairs and record observer 0 after one further grant."""

from collections import Counter
from gzip import decompress, compress
from itertools import combinations_with_replacement
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "panel.py"))
COSTS = (4, 17, 21, 26)
TARGET = ((19, 29), (88, 88), (19, 75), (48, 75)) + (
    (10, 48),
    (23, 29),
    (10, 29),
    (23, 27),
)
ARCHIVE = HERE / "reports.json.gz"


def verify_prep(row, base, words, pair, network):
    # The cleared root retains the next service parity. local/audit.py's
    # ledger assumes zero. Simultaneous remote grants can occupy both lanes.
    routes, priority = network(row)
    ids = row["ids"]
    hand = base.hand[ids].tolist()
    funds = Counter(ids.index(i) for i in pair)
    pos = [0] * 22
    lane = int(base.progress[0] % 2)
    while funds[22] != 2:
        assert any(funds[i] for i in range(22))
        incoming = {}
        for i, u in enumerate(ids):
            if u % 2 != lane:
                continue
            for _ in range(min(3, funds[i])):
                k = hand[i]
                assert words[i][pos[i]] == k
                pos[i] += 1
                hand[i] = (k + 1) % 3
                funds[i] -= 1
                j = routes[i][k]
                funds[j] += 1
                if j < 22:
                    incoming.setdefault(j, []).append(3 + priority[j].index(i))
        for j, letters in incoming.items():
            z = pos[j]
            pos[j] += len(letters)
            assert words[j][z : pos[j]] == bytes(sorted(letters))
        lane = 1 - lane
    assert list(map(len, words)) == pos
    return tuple(hand)


def acquire(S, row, reverse, probe=False):
    OP, reserve, admit, ledger = (
        S["OP"],
        S["reserve"],
        S["admit"],
        S["L"]["AUDIT"]["ledger"],
    )
    ids, opening = OP["setup"](202, row["reverse"], 1478)
    base, dates = OP["release"](opening, ids, OP["PULSES"]["A"], reverse)
    assert dates == row["at"] and ids == row["ids"] and ids[0] == 0
    assert [base.words(u).tobytes().hex() for u in ids] == row["words"]
    before = S["prior"](base)
    assert S["size"](base) == 87706
    result = {}
    for pair in TARGET if probe else combinations_with_replacement(sorted(ids[1:]), 2):
        b = reserve(base, pair)
        admit(b, pair, reverse=reverse)
        assert b.settled and not b.remaining
        if S["size"](b) != 87706 or S["prior"](b) != before:
            continue
        prep = F["suffix"](ids, base, b)
        hands = verify_prep(row, base, prep, pair, S["L"]["AUDIT"]["network"])
        assert hands == tuple(b.hand[ids].tolist())
        replies = {}
        for n in range(1, 27) if probe else COSTS:
            bank = reserve(b, {0: n})
            admit(bank, {0: n}, reverse=reverse)
            assert bank.settled and not bank.remaining
            tail = F["suffix"](ids, b, bank)
            final, _ = ledger(row, hands, tail, {0: n}, {}, {})
            assert final == tuple(bank.hand[ids].tolist())
            t = S["run"](b, reverse, ((0, 0, n),))
            assert bytes(t["word"]) == tail[0]
            assert t["marks"] == bank.front[0, b.credit[0] : bank.credit[0]].tolist()
            assert t["fields"] == S["fields"](bank)
            replies[n] = t
        result[pair] = replies
    return result


def main(record):
    s = run_path(str(F["LATE"] / "silent.py"))
    rows = [
        r
        for r in json.loads(decompress(s["L"]["PATH"].read_bytes()))
        if r["key"] == "A"
    ]
    assert [r["reverse"] for r in rows] == [False, True]
    out = []
    controls = []
    for row in rows:
        answers = acquire(s, row, False)
        assert answers == acquire(s, row, True)
        assert len(answers) == 169
        more = acquire(s, row, False, True)
        assert more == acquire(s, row, True, True) and list(more) == list(TARGET)
        assert all(more[p][n] == answers[p][n] for p in TARGET for n in COSTS)
        controls.append([[p, t] for p, t in more.items()])
        out.append(
            dict(
                priority=row["reverse"],
                near=row["near"][0],
                order=row["order"][0],
                pairs=[[pair, v] for pair, v in answers.items()],
            )
        )
        print("Both traversals agree at priority", row["reverse"], flush=True)
    for file, data in ((ARCHIVE, out), (HERE / "mixtures.json.gz", controls)):
        raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
        if record and not file.exists():
            with file.open("xb") as f:
                f.write(compress(raw, mtime=0))
        assert decompress(file.read_bytes()) == raw


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive once.")
    main(bool(sys.argv[1:]))
