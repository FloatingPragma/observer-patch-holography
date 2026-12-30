"""Buy the bilateral range instrument on copies of the actual free-release cuts."""

import gzip
import json
import sys
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
MOTION = run_path(str(HERE.parent / "read.py"))
LAB = run_path(str(MOTION["SOURCE"] / "acquire.py"))


def capture(width, doses):
    ref = MOTION["load"](HERE.parent / "books.json.gz")[str(width)]
    rows, _ = MOTION["compare"](ref)
    enrolled = {h: paths for h, paths, *_ in rows if h % 1_000_000 in (12, 788043)}
    arms = iter(("C3", "blank", "direct"))

    def visit(opening, pairs, loc, register, words, clock, bids):
        from continuation import reserve, advance_reserved

        arm = next(arms)
        c = ref["sources"][1]

        def complete(bank, funding):
            trial = reserve(bank, funding)
            advance_reserved(trial, funding)
            assert trial.settled and not trial.remaining
            return trial

        experiments = {}
        for h, paths in enrolled.items():
            original = ref["arms"][arm]["shots"][str(h)]
            selected = paths[MOTION["ARMS"].index(arm)]
            stations = list(
                dict.fromkeys([c, h, selected[1], paths[0][2], paths[2][2]])
            )
            assert len(stations) == 5
            watched = sorted(
                set(stations).union(
                    *(
                        {n for n in register(s)["doors"] if n is not None}
                        for s in stations
                    )
                )
            )

            def survey(cut):
                def book(stop):
                    full = words(cut, stop)
                    return {str(s): full.get(str(s), "") for s in watched}

                prices = {}
                for n in doses:
                    prices[str(n)] = {
                        str(s): book(complete(cut, {loc(s): n})) for s in stations
                    }
                return dict(
                    local={
                        str(s): [int(cut.hand[loc(s)]), *clock(cut, s)] for s in watched
                    },
                    blank=book(complete(cut, {})),
                    columns=prices,
                )

            live = reserve(opening, [loc(h)])
            advance_reserved(live, [loc(h)], limit=0)
            cuts = {"before": survey(opening), "launch": survey(live)}
            tickets = []
            while len(tickets) < 2:
                issued = int(live.debit.sum())
                live.advance(limit=1)
                delta = int(live.debit.sum()) - issued
                assert delta in (0, 1) and (not live.settled or delta)
                if delta:
                    leg = len(tickets) + 1
                    prefix = words(opening, live)
                    assert (
                        MOTION["flight"](h, prefix, ref["roster"])
                        == selected[: leg + 1]
                    )
                    tickets.append(prefix)
                    cuts[f"arrival_{leg}"] = survey(live)
            live.advance()
            assert live.settled and words(opening, live) == original["words"]
            assert bids(live) == original["bids"]
            cuts["cleared"] = survey(live)
            experiments[str(h)] = dict(stations=stations, prefixes=tickets, cuts=cuts)
        return experiments

    return LAB["mount"](width, continuation=visit, pending_at_20=False)


if __name__ == "__main__":
    args = sys.argv[1:]
    if not __debug__ or any(v not in ("--held", "--record") for v in args):
        raise SystemExit("Enable assertions. Use --held for the 192-grant exposure.")
    held = "--held" in args
    path = HERE / ("held.json.gz" if held else "books.json.gz")
    data = {str(w): capture(w, (192,) if held else (24, 96)) for w in (14, 18)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if "--record" in args:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, compresslevel=9, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("All paid cuts reproduced at both widths:", path.name)
