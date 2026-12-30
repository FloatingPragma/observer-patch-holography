"""Read the two prices from contact order and check against separate purchases."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PRE = run_path(str(HERE / "predict.py"))
tickets = PRE["LAB"]["tickets"]
load = PRE["load"]
# The ordinary Level 202 exposure reaches three sites beyond the first survey.
# These are public contact charts. The native run checks them against the mesh.
EXTRA = {128: [99, 95, 167], 204: [161, 253, 165], 208: [165, 257, 167]}


def tape(pages, h):
    return bytes.fromhex(pages[str(h)])


def reading(book, priority, a, b, f):
    """Stop at the later of the two first replies. Report raw and corrected counts."""
    ref = 3 + priority.index(f)
    replies = [3 + priority.index(h) for h in (a, b)]
    cuts = [book.index(slot) for slot in replies]
    raw = tuple(book[:end].count(ref) for end in cuts)
    corrected = tuple(n + (slot < ref) for n, slot in zip(raw, replies))
    return raw, corrected, book[:max(cuts)+1]


def bid(offers, h, c, roster, sink):
    """The task is a first issue from h through the door to c."""
    assert len(offers) == 2
    for offer in offers:
        tickets(offer, roster, sink)
        if offer:
            assert tape(offer, h)[0] == roster[h][0].index(c)
    assert offers[1]
    return 1 if offers[0] else 2


def compare(row, c, a, b, f, phase, roster, sink):
    raw, counts, prefix = reading(tape(row["clock"], c), roster[c][1], a, b, f)
    forecast = tuple(n-phase for n in counts)
    tickets(row["clock"], roster, sink)
    prices = tuple(bid(row[str(h)], h, c, roster, sink) for h in (a, b))
    assert forecast == prices
    return raw, counts, prefix, prices
