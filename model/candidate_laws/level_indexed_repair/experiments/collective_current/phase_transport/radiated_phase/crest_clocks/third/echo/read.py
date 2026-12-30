"""Recognize the complete echo messages from each receiving observer's raw words."""

from collections import defaultdict
from itertools import groupby
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
F, R, FC, RC, SD, RD = 62737, 62742, 63112, 62739, 62741, 62832
CODE = {2: 3, 3: 6}


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def decode(word, send, delimiter, clock, chart):
    """A run of repeats immediately preceding the delimiter identifies the tag."""
    src, end, mark = (3 + chart[1].index(v) for v in (send, delimiter, clock))
    dates = []
    n = tick = 0
    for i, op in enumerate(word):
        tick += int(op == mark)
        if end == op and n >= 3:
            assert n in (3, 4, 6, 7)
            dates.append((2 if n < 6 else 3, tick, i + 1, n))
        n = n + 1 if op == src else 0
    return dates


def check():
    original = load(HERE.parent / "books.json.gz")
    rows = load(HERE / "books.json.gz")
    profiles = {}
    for key, row in rows.items():
        rev, arm, w, on = key.split("/")
        wait, enabled = int(w), int(on)
        old = original[f"4/{rev}/0/{arm}"]
        chart = {int(k): v for k, v in row["chart"].items()}
        words = {int(k): bytes.fromhex(v) for k, v in row["words"].items()}
        tags = decode(words[R], F, SD, RC, chart[R])
        answers = decode(words[F], R, RD, FC, chart[F])
        expected = {"three": [2, 3], "first_two": [2], "blank": []}[arm]
        assert [r[0] for r in tags] == expected
        assert [r[0] for r in answers] == (expected if enabled else [])
        # List the exact local word positions of every funded message receipt
        # and issue. Check independent source and receiver counters on each.
        extra = defaultdict(set)
        confirmed = []
        mirrors = {}
        for block in row["extra"]:
            sign = block["decoded"]
            d = CODE[sign]
            tag = block["role"] == "tag"
            s, v, se = (F, R, SD) if tag else (R, F, RD)
            terms = block["tickets"]
            assert len(terms) == 3 * d + 3
            assert [int(t[0]) for t in terms] == [s] * (3 * d) + [se] * 3
            for pos in range(0, len(terms), 3):
                turn = terms[pos : pos + 3]
                assert sorted(t[2] for t in turn) == [0, 1, 2]
            first = terms[0][6]
            for t in terms:
                u, peer, out, rx, issues, intakes, i, j = map(int, t)
                assert (
                    out < 3 <= rx < 6
                    and chart[u][0][out] == peer
                    and chart[peer][1][rx - 3] == u
                )
                assert words[u][i] == out and words[peer][j] == rx
                assert sum(op < 3 for op in words[u][: i + 1]) == issues
                assert sum(op >= 3 for op in words[peer][: j + 1]) == intakes
                assert i not in extra[u] and j not in extra[peer]
                extra[u].add(i)
                extra[peer].add(j)
            (last,) = [t[7] for t in terms[-3:] if int(t[1]) == v]
            matches = tags if tag else answers
            (record,) = [m for m in matches if m[0] == sign]
            assert (record[2], record[3]) == (last + 1, block["length"])
            if tag:
                # The eligible crest is a genuine completed science intake immediately
                # before the posting, checked only after all purchases are identified.
                confirmed.append((sign, first))
                mirrors[sign] = last
            else:
                prefix = words[R][mirrors[sign] + 1 : first]
                assert prefix.count(3 + chart[R][1].index(RC)) == wait
        # Reconstruct the far science stream from its own raw book. A posting
        # appends 9 or 18 paid issues to a normal turn of at most three jobs.
        local_extra = set()
        for outgoing, group in groupby(enumerate(words[F]), lambda v: v[1] < 3):
            if outgoing:
                positions = [j for j, _ in group]
                if len(positions) > 3:
                    n = 9 if len(positions) <= 12 else 18
                    assert 1 <= len(positions) - n <= 3
                    local_extra.update(positions[-n:])
        for sign, _, terminal, _ in answers:
            local_extra.update(range(terminal - CODE[sign] - 1, terminal))
        assert local_extra == extra[F]
        for u, wire in words.items():
            science = bytes(x for j, x in enumerate(wire) if j not in extra[u])
            if str(u) in old["books"]:
                assert science.hex() == old["books"][str(u)]
        fclock = 3 + chart[F][1].index(FC)
        for sign, first in confirmed:
            prefix = [op for j, op in enumerate(words[F][:first]) if j not in extra[F]]
            # A full paid turn closed the enrolled three-payer intake.
            assert prefix[-6:-3] == [3, 4, 5] and sorted(prefix[-3:]) == [0, 1, 2]
            assert prefix.count(fclock) == {2: 7, 3: 11}[sign]
        for s, ft, local, _ in answers:
            wanted = {2: 7 + wait, 3: 12}[s]
            assert ft == wanted
            keep = [op for j, op in enumerate(words[F][:local]) if j not in extra[F]]
            assert keep.count(chart[F][0].index(R)) == wanted
            assert len(keep) == ({1: 46, 2: 52} if s == 2 else {1: 70, 2: 74})[wait]
            if s == 3:
                assert local == {1: 108, 2: 112}[wait]
        for s, t, _, n in tags:
            assert t == {2: 7, 3: 11}[s] and n == CODE[s] + 1
        # All waits and reply controls for one launch return the same baseline.
        fingerprint = (row["sha256"], row["kept"], row["active"])
        assert profiles.setdefault((rev, arm), fingerprint) == fingerprint
        assert row["kept"] > 2_000_000
    assert len(rows) == 14
    print("Both windows, far crest dates 7 and 11. Replies at far 8,12 or 9,12.")
    print(
        "Final reply advances from far entry 108 to 112 under the additional reflector tick."
    )
    print(
        "Third-path deletion, blank and unpowered reply controls agree with the local decoder."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
