"""Cross-check five complete local clocks on the 54 q97 payment histories."""
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PAYER = run_path(str(HERE / "fourth_clock.py"))
C, R = PAYER["C"], PAYER["R"]
READERS = (16, 7, 33, 35, 52)
UNIT = 24 * 183  # All vertices and a strict point are integral in these units.


def fork(row):
    """What can 16 tell by its second launch? Return the two matched readings at 33."""
    sender, receiver = (bytes.fromhex(row["words"][s]) for s in ("16", "33"))
    early = int(sender[1] == 5)
    times = dict(PAYER["phase"](row["words"], early))
    received = []
    for cut in ("before", "after"):
        i, j = (row[cut][s] for s in ("16", "33"))
        assert sender[i] == 1 and receiver[j] == 3
        assert sender[:i].count(1) == receiver[:j].count(3)
        received.append(times[33, j])
    marks = row["front"]["16"][:sum(t >= 3 for t in sender[:i])]
    return (sender[:i+1], marks), received


def indistinguishable(panel):
    pairs = 0
    for early in range(2):
        for j in (8, 14, 60):
            base = f"{early}/{j}/"
            a, b = [panel["arms"][base + str(x) + "/" + str(1 + (j == 60) - x)]
                    for x in range(2)]
            first, (u, v) = fork(a)
            other, (s, t) = fork(b)
            assert first == other and u == s
            assert v - u == 12 * 1024 and t - s == 12 * 1024 + 2
            pairs += 1
    return pairs


def dates(u, word, h, g):
    """Each date uses only the local word through that operation, in the chosen units."""
    early = (u == 16 and word[1] == 5) or (u == 33 and word[1] == 1)
    start, group = {16: (3 + early, 0), 7: (4, -1), 33: (5 + early, 0),
                    35: (3, -2), 52: (0, -2)}[u]
    scale = UNIT
    issue = {
        16: (3*scale, (3*scale-g)//2, 2*scale),
        7: (9*scale, 8*scale, 33*scale//4),
        33: (8*scale, 8*scale+(3*early-2)*g, 8*scale-g),
        35: (9*scale, 8*scale, 17*scale//2),
    }
    assert word[start] >= 3
    for i in range(start, len(word)):
        code = word[i]
        if code >= 3:
            if i == start or word[i-1] < 3:
                group += int(i != start)
                first = i
            if group == 70:
                return
            place = i - first
            if u in (16, 52):
                phase = (place-2)*scale
                if u == 16 and place == 2:
                    phase += (2*early-1)*3*g//2
            elif u == 7:
                phase = (3+place)*scale
            else:
                phase = (11+2*place)*scale//2
                if code == 4:
                    assert place == 1
                    phase += (3*word[:i].count(4)-int(u == 35))*h
        elif u == 52:
            phase = 9*scale//2 + (sum(t < 3 for t in word[:i])-1)*h
        else:
            phase = issue[u][code]
        if group >= 0:
            yield i, 12*scale*group + phase
    raise AssertionError("Incomplete clock window")


def verify(row, roster):
    watch = {u: [] for u in READERS}
    words = {u: bytes.fromhex(row["words"][str(u)]) for u in watch}
    edges, order, _ = C["graph"](row, roster, None, fixed={}, scale=UNIT//2, watch=watch)
    for h, g in ((0, 0), (0, UNIT//4), (24, 0), (24, UNIT//4), (1, UNIT//6)):
        strict = h == 1
        flight = 4*UNIT + g//2
        fixed = {}
        marks = 0
        for u, word in words.items():
            previous = None
            for i, t in dates(u, word, h, g):
                if previous is not None:
                    assert t - previous >= int(strict)
                previous = t
                x, recipient = watch[u][i]
                if recipient is not None:
                    t += flight if {u, recipient} == {16, 33} else 2*UNIT
                assert fixed.setdefault(x, t) == t
                marks += 1
        # The network's coefficient multiplies the extra travel above two.
        extra = flight - 2*UNIT
        assert C["solve"]((edges, order, fixed), extra, extra, strict)
    return marks, len(edges)-row["loss"]


def necessity(row, roster):
    """Check the contacts forcing the price and the two strict upper limits."""
    watch = {u: [] for u in READERS}
    C["graph"](row, roster, None, fixed={}, watch=watch)
    price = dict(dates(33, bytes.fromhex(row["words"]["33"]), 1, UNIT//6))
    early = int(row["words"]["16"].startswith("0305"))
    for offset, receiver, receipt in (
        (6 + early, 33, 5 + early), (7 + early, 7, 11),
    ):
        x, dest = watch[16][offset]
        assert dest == receiver and watch[receiver][receipt] == (x, None)
    a = 8 + early
    assert [dest for _, dest in watch[33][a:a+3]] == (
        [54, 52, 16] if early else [16, 54, 52]
    )
    for k, v, j in [(a+1 if early else a+2, 52, 10), (a+2 if early else a, 16, 11+early)]:
        assert watch[33][k] == (watch[v][j][0], v)
    assert price[a-1] == 15*UNIT//2
    if early:
        assert price[392] == (12*69*UNIT + 13*UNIT//2 + 183)
        assert price[393] == (12*69*UNIT + 15*UNIT//2)


def histories():
    old = R["load"](HERE.parent / "books.json.gz", R["T"]["DIGEST"])
    p, q = old.values()
    assert p["roster"] == q["roster"]
    for label in ("early-full", "late-full"):
        row = p["arms"][label]
        assert row["words"] == q["arms"][label]["words"]
        yield row, p["roster"]
    for data in (R["load"](HERE / "replies.json.gz", R["DIGEST"]),
                 R["load"](HERE / "middle.json.gz", R["MIDDLE"]), PAYER["capture"]()):
        a, b = data.values()
        assert a == b
        for row in a.get("arms", a).values():
            yield row, p["roster"]


def at79(row, roster, h, g):
    """Use the registered 52 reports at 79 only, then compare the matched issues."""
    word = bytes.fromhex(row["words"]["79"])
    direct = roster["79"][1].index(52) + 3
    group = -1
    earlier = tick = 0
    received = {}
    for c in word:
        tick += c >= 3
        if c != direct:
            continue
        mark = row["front"][tick-1]
        if earlier:
            jump = mark - previous
            assert 2 <= jump <= 6
            group += (jump + 2)//3
        if group >= 70:
            break
        if group >= 0:
            received[earlier] = 12*group*UNIT + 13*UNIT//2 + (3*earlier+1)*h
        previous = mark
        earlier += 1
    source = bytes.fromhex(row["words"]["52"])
    door = roster["52"][0].index(79)
    predicted = {source[:i].count(door): t + 2*UNIT
                 for i, t in dates(52, source, h, g) if source[i] == door}
    assert received == predicted
    return len(received)


def transfer():
    third = run_path(str(HERE / "third.py"))
    a, b = third["purchases"]().values()
    assert a == b and len(a) == 8
    _, roster = next(histories())
    marks = payments = agreed = 0
    for row in a.values():
        n, m = verify(row, roster)
        marks += n
        payments += m
        n = at79(row, roster, 1, UNIT//6)
        assert n == at79(row, roster, 0, 0)
        agreed += n
    assert (marks, payments, agreed) == (15872, 301536, 488)
    return marks, payments, agreed


def check():
    panels = R["load"](HERE / "replies.json.gz", R["DIGEST"])
    _, roster = next(histories())
    for panel in panels.values():
        assert indistinguishable(panel) == 6
        for early in range(2):
            trials = panel["arms"]
            necessity(trials[f"{early}/14/0/0"], roster)
    totals = [verify(row, roster) for row, roster in histories()]
    count = len(totals), sum(n for n, _ in totals), sum(n for _, n in totals)
    assert count == (54, 107126, 2482662)
    return count


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
    print(transfer())
