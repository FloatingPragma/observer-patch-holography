"""Read a passive five-home pointer after the matched native catch on Level 202."""

import argparse
import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
PREP = run_path(str(HERE.parent / "acquire.py"))
P, V, A, B, C = (PREP[key] for key in ("P", "V", "A", "B", "C"))
STRIP = (C, 32674416, 32674423, 32674418, 32674429)
SOURCES = (33360904, 32674377, 32674420, B, 32674404)
COMMON = (1, 2, 3, 4, 4)
HALF = (0, 2, 2, 4)
MENU = ("direct", "mixed-returned", "AA", "AB", "BA", "BB")
PROBES = {
    "caught": ("caught",),
    "parked": (),
    "replacement": (0,),
    "middle": (2,),
    "three-end": ("caught", 0, 0),
    "both-second": ("caught", 1, 1),
    "both-middle": ("caught", 2, 2),
    "mixed": ("caught", 1, 2),
    "mixed-reverse": ("caught", 2, 1),
    "parked-mixed": (1, 2),
    "plus": (*COMMON, 1),
    "minus": (*COMMON, 0),
    "caught-plus": ("caught", *COMMON, 1),
    "caught-minus": ("caught", *COMMON, 0),
    "replacement-plus": (0, *COMMON, 1),
    "replacement-minus": (0, *COMMON, 0),
    "half": HALF,
    "two-halves": 2 * HALF,
}


def collect(width, reverse, programs=None):
    standard = programs is None
    if standard:
        programs = PROBES
    base, ids, _ = PREP["FLIGHTS"]["apparatus"](width, reverse, None)
    from engine import FIELDS, View, native

    archive = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    cards = archive[str(int(reverse))]
    assert not base.mask.any()
    assert base.stock.sum() == np.count_nonzero(base.stock) == 29
    assert set(STRIP).isdisjoint(SOURCES)
    for j, u in enumerate(STRIP):
        assert set(P.chart(u)).intersection(STRIP) == set(
            STRIP[max(j - 1, 0) : j] + STRIP[j + 1 : j + 2]
        )
    for j, u in enumerate(SOURCES):
        assert set(P.chart(u)).intersection(STRIP) == {STRIP[j]}

    def replay(name, program):
        card = cards[name]
        size = (
            540
            if program == "cycle"
            else max(50, 3 * len(programs.get(program, ())) + 9)
        )
        b = P.reserve(base, {ids[u]: size for u in (V, A, B, *STRIP, *SOURCES)})
        view = View(*(getattr(b, f).ctypes.data for f in FIELDS))

        def apply(codes):
            arr = np.array(codes, dtype=np.int32)
            assert (
                native().mounted(
                    ctypes.byref(view),
                    b.a.sink,
                    b.a.bea,
                    b.front.shape[1],
                    arr.ctypes.data,
                    len(arr),
                )
                == 0
            )

        def grant(u, n=1):
            apply([-ids[u] - 1, n])

        def issue(u):
            apply([ids[u]])
            debit = int(b.words(ids[u])[-1])
            v = P.chart(u)[debit % 8]
            credit = int(b.words(ids[v])[-1])
            assert debit < 3 and 3 <= credit < 6
            assert b.a.priority[ids[v], credit - 3] == ids[u]
            return [u, v, int(b.debit[ids[u]]), int(b.credit[ids[v]]), debit, credit]

        def park(v):
            assert b.stock[ids[v]] >= 1
            b.stock[ids[v]] -= 1

        grant(V, card["grants"].count(V))
        for u, v, debit, credit, keep in card["sales"]:
            grant(u)
            assert issue(u)[:4] == [u, v, debit, credit]
            if not keep:
                park(v)
        incoming = [issue(V) for _ in range(3)]
        assert [t[:4] for t in incoming] == card["release"]
        assert incoming[-1][0:4] == [V, C, 3, 1] and b.stock[ids[C]] == 2
        park(C)
        # Set each opening from its own last paid door. Withdraw each
        # enrollment payout at arrival before any other registered action.
        enrollment = []
        for u in STRIP:
            if b.stock[ids[u]] == 0:
                grant(u)
            assert b.stock[ids[u]] == 1
            outside = next(v for v in P.chart(u) if v not in STRIP)
            for _ in range(3):
                grant(u)
                t = issue(u)
                park(t[1])
                enrollment.append(t)
                if t[1] == outside:
                    break
            assert t[1] == outside
        assert all(b.stock[ids[u]] == 1 for u in STRIP)

        def settle(u):
            payments = []
            while u in STRIP:
                t = issue(u)
                payments.append(t)
                u = t[1]
            # The receiver outside the apparatus keeps its terminal payout.
            return payments

        # Restore the same outward cycle after every true input. All three
        # issues are funded, so each delivered pulse costs three purchases.
        emitter_setup = []
        for target, payer in zip(STRIP, SOURCES, strict=True):
            if b.stock[ids[payer]] == 0:
                grant(payer)
            doors = P.chart(payer)
            previous = doors[(doors.index(target) - 1) % 3]
            for _ in range(3):
                grant(payer)
                t = issue(payer)
                park(t[1])
                emitter_setup.append(t)
                if t[1] == previous:
                    break
            assert t[1] == previous

        def inject(j):
            target, payer = STRIP[j], SOURCES[j]
            entries = []
            for i in range(3):
                grant(payer)
                t = issue(payer)
                entries.append(t)
                if i:
                    assert t[1] not in STRIP
                    park(t[1])
                else:
                    assert t[1] == target
            return entries

        result = dict(
            incoming=incoming,
            enrollment=enrollment,
            emitter_setup=emitter_setup,
            pulses=[],
        )
        for pulse in [None] * 144 if program == "cycle" else programs.get(program, ()):
            if pulse is None:
                grant(C)
                entries, start = [], C
            elif pulse == "caught":
                b.stock[ids[C]] += 1  # Release the original held on C credit 1.
                entries, start = [], C
            else:
                entries, start = inject(pulse), STRIP[pulse]
            result["pulses"].append([entries, settle(start)])
        if program == "other-sites":
            for u in STRIP[1:]:
                grant(u)
                result["pulses"].append([[], settle(u)])
        assert all(b.stock[ids[u]] == 1 for u in STRIP)
        return result

    issuers = {*STRIP, *SOURCES, V}
    roster = issuers | {v for u in issuers for v in P.chart(u)}
    names = {local: u for u, local in ids.items()}
    return dict(
        neighbours={u: P.chart(u) for u in roster},
        priority={
            u: [names.get(int(k)) for k in base.a.priority[ids[u]]] for u in roster
        },
        calibration={}
        if not standard
        else {s: replay("direct", s) for s in ("cycle", "other-sites")},
        cases={
            k: {s: replay(k, s) for s in programs}
            for k in (MENU if standard else ("AA",))
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument(
        "--equal-parts",
        action="store_true",
        help="test equal halves and three-component sums",
    )
    args = parser.parse_args()
    assert __debug__
    programs = (
        run_path(str(HERE / "parts_program.py"))["programs"]()
        if args.equal_parts
        else None
    )
    result = {}
    for reverse in (False, True):
        first = collect(4, reverse, programs)
        assert first == collect(7, reverse, programs)
        result[int(reverse)] = first
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / ("parts.json.gz" if args.equal_parts else "books.json.gz")
    if args.record:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Equal-part preparations and their combined payments agree at both widths."
        if args.equal_parts
        else "All six intakes, calibrated cycle and real external pulses agree at both widths."
    )
