"""Run the post-flight relay clock and an independent work-ruler exposure."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
TRACK = run_path(str(HERE.parent / "acquire.py"))
F, W = TRACK["F"], TRACK["W"]
RULER = run_path(str(TRACK["ROUND"] / "ruler.py"))["RULER"]
STATIONS = (2027, 2004, 2011, 1994)


def setup(mode, flipped, rings):
    held = mode in ("through", "divert")
    base = "solo" if held else mode
    opening, _, core = F["shoot"](0, 3, base, "long", flipped, survey_cuts=True)
    cells = set(core)
    for _ in range(rings):
        cells |= {v for u in cells for v in W.chart(u)}
    mesh = W.native_map(cells)
    pos = {2 * h + k: 2 * j + k for j, h in enumerate(mesh.names) for k in (0, 1)}
    stock, hand, priority = mesh.stock.copy(), mesh.hand.copy(), mesh.priority.copy()
    for u, j in core.items():
        i = pos[u]
        stock[i], hand[i] = opening.stock[j], opening.hand[j]
        if flipped:
            used = [int(v) for v in priority[i] if v >= 0]
            priority[i] = [*reversed(used), *([-1] * (3 - len(used)))]
    if held:
        assert stock[pos[1996]] == 0 and stock[pos[1619]] == 1
        stock[pos[1619]] = 0
        hand[pos[1996]] = W.chart(1996).index(1999 if mode == "through" else 1619)
    return replace(mesh, stock=stock, hand=hand, priority=priority), pos


def release(mode, flipped, rings, driver_on=None):
    """Optionally admit the donor on a named station's first receipt."""
    mesh, pos = setup(mode, flipped, rings)
    stock = mesh.stock.copy()
    stock[pos[2027]] += 1
    science = W.Settlement(replace(mesh, stock=stock))
    while not science.debit[pos[2027]]:
        science.advance(limit=1)
    donors = {
        "hit": {1999: 1},
        "local": {1994: 1},
        "preset": {},
        "solo": {},
        "through": {1996: 2},
        "divert": {1996: 2},
    }[mode]
    funding = {2027: 1, **donors}
    positions = {pos[u]: n for u, n in funding.items()}
    admissions = [
        [u, int(science.credit[pos[u]] + science.debit[pos[u]])] for u in funding
    ]
    bids = {}
    if mode in ("through", "divert"):
        bids["opening"] = {
            u: [TRACK["basket"](science, pos, u, n) for n in range(3)]
            for u in (1996, 1619)
        }
    science = W.reserve(science, positions)
    if driver_on is None:
        W.advance_reserved(science, positions, limit=0)
    else:
        donor, = donors
        assert mode in ("through", "hit") and not science.credit[pos[driver_on]]
        W.advance_reserved(science, [pos[2027]], limit=0)
        while not science.credit[pos[driver_on]]:
            assert not science.settled
            science.advance(limit=1)
        assert not science.credit[pos[donor]] and not science.debit[pos[donor]]
        W.advance_reserved(science, {pos[donor]: donors[donor]}, limit=0)
    assert not science.remaining
    while not science.sent[pos[2030], W.chart(2030).index(2027)]:
        assert not science.settled
        science.advance(limit=1)
    pilot = TRACK["words"](science, pos)
    start = science.credit + science.debit
    science.advance()
    tail = TRACK["words"](science, pos, start)
    assert not science.stock[mesh.sink]
    return science, pos, dict(
        funding=funding, admissions=admissions, pilot=pilot, clearance=tail, bids=bids
    )


def interrogate(science, pos, flight, *, catcher_bids=False):
    mesh = science.a
    back = {i: u for u, i in pos.items()}
    bids = dict(flight["bids"])
    touched = set(flight["pilot"]) | set(flight["clearance"])
    echoes = {}
    for caller, reflector in ((2004, 2027), (2027, 2004)):
        edge = [caller, reflector]
        past = science
        rows = []
        for _ in range(2):
            funds = {pos[caller]: 6}
            current = W.reserve(past, funds)
            W.advance_reserved(current, funds, limit=0)
            begin = current.credit + current.debit
            i = pos[reflector]
            inc = 3 + list(current.priority[i]).index(pos[caller])
            out = W.chart(reflector).index(caller)
            heard = replied = False
            while not replied and not current.settled:
                prev = current.credit[i] + current.debit[i]
                current.advance(limit=1)
                for word in current.words(i)[prev:]:
                    if word % 8 == inc:
                        heard = True
                    elif heard and word % 8 == out:
                        replied = True
            assert replied and not current.stock[mesh.sink]
            pages = TRACK["words"](current, pos, begin)
            rows.append({"words": pages})
            touched.update(pages)
            past = current
        echoes[str(caller)] = rows

    # All potentially used slots at every station with a book are true
    # complete-sphere neighbours; reject artificial boundary contacts.
    def roster(u):
        i = pos[u]
        doors = [back.get(int(k)) for k in mesh.near[i]]
        assert doors == [None if W.drain(v // 2) else v for v in W.chart(u)]
        return {
            "doors": doors,
            "incoming": [back.get(int(k)) for k in mesh.priority[i]],
        }

    if bids or catcher_bids:
        bids["closed"] = {u: [TRACK["basket"](science, pos, u)] for u in (2037, 2042)}
        for cut in bids.values():
            for assays in cut.values():
                for _, pages in assays:
                    touched.update(pages)
    charts = {u: roster(u) for u in sorted(touched)}
    return dict(flight, charts=charts, echoes=echoes, bids=bids)


def collect(mode, flipped, rings):
    science, pos, flight = release(mode, flipped, rings)
    result = interrogate(science, pos, flight)
    if mode in ("through", "divert") and not flipped:
        inner = set(STATIONS) | {1999}
        watched = inner | {v for u in inner for v in W.chart(u)}
        ends = [2027, 2004, 1994, 1999]
        result["ruler"] = dict(
            near={u: W.chart(u) for u in inner},
            priority={u: W.priorities(u) for u in watched},
            stock={u: int(science.stock[pos[u]]) for u in watched},
            hand={u: int(science.hand[pos[u]]) for u in inner},
            ends=ends,
            dose=384,
            commissioning=RULER["commission"](science, inner, watched, pos),
            rows={
                str(u): RULER["survey"](science, inner, watched, pos, u, 384)
                for u in (None, *ends)
            },
        )
    return result


def capture():
    out = {}
    for flipped in (0, 1):
        for mode in ("hit", "local", "preset", "solo", "through", "divert"):
            a = collect(mode, flipped, 7)
            assert a == collect(mode, flipped, 10)
            out[f"{mode}/{flipped}"] = a
    return out


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    raw = json.dumps(capture(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:] and not dest.exists():
        with dest.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("Reproduced both collars and both source settings.")
