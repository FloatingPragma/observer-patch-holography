"""Survey the same five stations before, after, and with exchanged report selectors."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
SIX = run_path(str(HERE.parent / "read.py"))
PHASE = HERE.parents[2]
PREP = run_path(str(PHASE / "acquire.py"))
load = SIX["load"]
channel = SIX["CHANNEL"]


def capture(width):
    standards = load(PHASE / "dates.json.gz")[str(width)]["tests"]
    old = load(HERE.parent / "books.json.gz")[str(width)]
    w, z = old["w"], old["z"]
    sector = set(SIX["SECTOR"])
    cases = {}
    landmarks = [w, *old["roster"][str(w)]["doors"], z]
    assert len(set(landmarks)) == 5 and None not in landmarks
    pilots = channel["date_decoder"](standards["00/00"], z)

    def visit(rig, cut, s, x, record):
        if (s, x) not in sector and (s, x) != ("00", "00"):
            return
        loc, give, names = rig["loc"], rig["give"], rig["homes"]
        mesh = rig["mesh"]
        watched = sorted(
            set(landmarks)
            | {names[j] for h in landmarks for j in mesh.near[loc(h)] if j < mesh.sink}
        )
        observed = {}

        def survey(bank, pilot=False):
            assert bank.settled and not bank.remaining
            quiet = give(bank, [])
            assert not record(bank, quiet)
            rows = {}
            if pilot:
                early = give(bank, [25])
                assert early.settled
                grant = record(bank, early)
                assert "25" in grant
                early_rows = {}
            for n in (24, 96):
                cols = {}
                extra = {}
                for h in landmarks:
                    paid = give(bank, [h] * n)
                    assert paid.settled and not paid.remaining
                    tape = record(bank, paid)
                    cols[str(h)] = {str(j): tape.get(str(j), "") for j in watched}
                    if pilot:
                        first = give(early, [h] * n)
                        after = give(paid, [25])
                        for field in ("stock", "hand", "credit", "debit", "sent"):
                            assert np.array_equal(
                                getattr(first, field), getattr(after, field)
                            )
                        early_books = record(early, first)
                        extra[str(h)] = {
                            str(j): early_books.get(str(j), "") for j in watched
                        }
                rows[str(n)] = cols
                if pilot:
                    early_rows[str(n)] = extra

            def pack(at, measurements):
                return dict(
                    local={
                        j: [
                            int(at.hand[loc(j)]),
                            int(at.credit[loc(j)]),
                            int(at.debit[loc(j)]),
                        ]
                        for j in watched
                    },
                    columns=measurements,
                )

            baseline = pack(bank, rows)
            if pilot:
                return baseline, dict(words=grant, book=pack(early, early_rows))
            return baseline

        if (s, x) in sector:
            observed["before"] = survey(cut)
        base = (s, x) == ("00", "00")
        programs = ("pilot11", "pilot12") if base else ("ordinary", "crossed")
        settings = standards[s + "/" + x]
        for mode in programs:
            standard = settings[mode if base else "ordinary"]
            sites = []
            for i, (h, author, stamp) in enumerate(standard["meters"]):
                side, role = divmod(i, 3)
                t, holder_index = divmod(int(cut.page[loc(h), (0, 7)[side]]), 1 << 32)
                assert holder_index and (names[holder_index - 1], t) == (author, stamp)
                choice = int(mode[-2:][side]) if base else t - 2
                if mode == "crossed" and side == 1:
                    assert choice in (1, 2)
                    choice = 3 - choice
                if role == choice:
                    sites.append(h)
            assert len(sites) == 2
            end = give(cut, [h for h in sites for _ in range(16)])
            rep = record(cut, end)
            if mode != "crossed":
                assert sites == standard["funded"] and rep == standard["words"]
            code = channel["decode"](channel["receipts"](rep[str(z)]), pilots)
            assert tuple(code) == (
                1,
                int(mode[-1])
                if base
                else (
                    SIX["sums"]((s, x))[1]
                    if mode == "ordinary"
                    else 3 - SIX["sums"]((s, x))[1]
                ),
            )
            if mode == "ordinary" or base:
                sur, guided = survey(end, pilot=True)
            else:
                sur = survey(end)
            observed[mode] = dict(
                book=sur,
                funded=sites,
                to_z=rep[str(z)],
                credits=[int(end.credit[loc(h)]) for h in (w, z)],
            )
            if mode == "ordinary" or base:
                observed[mode]["guide"] = guided
        cases[s + "/" + x] = observed

    setup = PREP["capture"](width, on_report=visit)
    assert setup["shots"] == load(PHASE / "books.json.gz")[str(width)]["shots"]
    roster = setup["roster"]
    assert len(cases) == 7
    return dict(landmarks=landmarks, roster=roster, cases=cases)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = {str(w): capture(w) for w in (3, 5)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, compresslevel=6, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Both collars reproduced every pre-report, selected, exchanged and pilot survey."
    )
