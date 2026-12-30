"""Read the four held motor stamps as actual credits and as all local entries."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "read.py"))["LAB"]


def check(panel):
    chart = panel["roster"]
    b = panel["trials"]["ring"]["0"]["trials"]["15/2"]["timing"]
    _, tickets, _ = LAB["OPT"]["books"](b["prior"], b["words"], chart)
    path = LAB["OPT"]["ordinary"](
        15, tickets, {u for u in tickets if u[0] in b["drivers"]}
    )
    y, received = path[-2][1]
    assert y % 10**6 == 788051 and path[-1][0] == (y, 16) and received == 14
    payer = b["clocks"][str(y)]
    marks = sorted(v[1] for u, v in tickets.items() if u[0] == payer and v[0] == y)
    entries = marks[6:10]
    assert entries == [12, 13, 15, 17]
    words = bytes.fromhex(b["prior"][str(y)] + b["words"][str(y)])

    def credit(j):
        return sum(word % 8 >= 3 for word in words[:j])

    assert [credit(j) - credit(entries[0]) for j in entries] == [0, 1, 3, 4]
    assert [credit(j) - credit(13) for j in (13, 14, 15, 17)] == [0, 1, 2, 3]
    assert words[15] % 8 < 3
    print(
        "Y: four successive motor stamps 12/13/15/17 have incoming-credit offsets 0/1/3/4."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for panel in LAB["load"](HERE / "clocked.json.gz").values():
        check(panel)
