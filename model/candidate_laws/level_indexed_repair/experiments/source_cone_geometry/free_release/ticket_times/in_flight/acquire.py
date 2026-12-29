"""Pay for the W work survey on forks of the same ordinary signal in flight."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
EXT = run_path(str(HERE.parent / "excursions.py"))
RADAR = run_path(str(EXT["LABDIR"] / "acquire.py"))
load = RADAR["load"]
N = 96


def capture(width, selected):
    early = load(EXT["LABDIR"] / "books.json.gz")[width]
    later = load(EXT["LABDIR"] / "extension" / "books.json.gz")[width]
    source = load(EXT["LABDIR"].parent / "books.json.gz")[width]
    records = {}

    def visit(rig, cut, s, x, record):
        name = s + "/" + x
        if name not in selected:
            return
        anchor_index, shot, first, last, credit = selected[name]
        give, loc, homes = rig["give"], rig["loc"], rig["homes"]
        stations = early["landmarks"]
        anchors = stations[:4]
        anchor = stations[anchor_index]
        old = early["rows"][early["settings"][name]]
        assay = source["cases"][name]["ordinary"]
        bank = give(cut, [h for h in assay["funded"] for _ in range(16)])
        rep = record(cut, bank)
        assert rep[str(stations[-1])] == old["report"] == assay["to_z"]
        train = [rec["query"] for rec in old["drivers"][anchor_index]] + later["rows"][
            later["settings"][name]
        ][anchor_index]

        def dates(b):
            return [int(b.credit[loc(h)]) for h in stations]

        assert dates(bank) == old["start"]
        for trial in train[: shot - 1]:
            end = give(bank, [anchor])
            assert (
                end.settled
                and record(bank, end) == trial["words"]
                and dates(end) == trial["clocks"]
            )
            bank = end
        untouched = bank
        end = give(untouched, [anchor])
        trial = train[shot - 1]
        entire = record(untouched, end)
        assert entire == trial["words"] and dates(end) == trial["clocks"]
        ray = EXT["R"]["check_ray"](
            anchor, dates(untouched), trial, stations, later["roster"]
        )
        assert ray[first] == ray[last] == anchor and anchor not in ray[first + 1 : last]
        final = {h: give(end, [h] * N) for h in anchors}
        cuts = {}

        def equality(left, right):
            return all(
                np.array_equal(getattr(left, k), getattr(right, k))
                for k in ("stock", "hand", "sent", "credit", "debit")
            )

        def survey(at, key):
            natural = give(at, [])
            if key != "before":
                assert equality(natural, end)
            control = record(at, natural)
            columns = {}
            support = set(str(v) for v in anchors) | set(control)
            for h in anchors:
                paid = give(at, [h] * N)
                assert paid.settled and not paid.remaining
                if key != "before":
                    assert equality(paid, final[h])
                columns[str(h)] = record(at, paid)
                support.update(columns[str(h)])
            clocks = {
                j: [
                    int(at.hand[loc(int(j))]),
                    int(at.credit[loc(int(j))]),
                    int(at.debit[loc(int(j))]),
                ]
                for j in support
            }
            surplus = [homes[j] for j in np.flatnonzero(at.stock[:-1] > 1)]
            assert (
                not surplus
                if key in ("before", "after")
                else surplus == [ray[int(key)]] and at.stock[loc(surplus[0])] == 2
            )
            cuts[key] = dict(
                local=clocks, control=control, columns=columns, owner=surplus
            )

        survey(untouched, "before")
        survey(end, "after")
        # The supported reserve operation accepts any committed half-service prefix.
        # Only the signal is admitted on this baseline. The 96-grant branches are separate copies.
        live = give(untouched, [anchor], limit=0)
        start = int(untouched.debit.sum())
        step = 0
        while step < last:
            previous = step
            live.advance(limit=1)
            step = int(live.debit.sum()) - start
            assert step in (previous, previous + 1)
            if first <= step <= last and step > previous:
                idx = loc(ray[step])
                assert int(live.credit[idx] - untouched.credit[idx]) == ray[
                    1 : step + 1
                ].count(ray[step])
                survey(live, str(step))
        live.advance()
        assert live.settled and not live.remaining and equality(live, end)
        assert record(untouched, live) == entire
        records[name] = dict(
            landmarks=stations,
            anchor=anchor_index,
            shot=shot,
            first=first,
            last=last,
            credit=credit,
            start=dates(untouched),
            cuts=cuts,
        )
        print(width, name, "fully priced native cuts", len(cuts) - 2, flush=True)

    regs = RADAR["PREP"]["capture"](int(width), on_report=visit)
    assert set(records) == set(selected)
    return dict(roster=regs["roster"], records=records)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    selected = {}
    for width, _, name, _, _, best in EXT["cases"]():
        selected.setdefault(width, {})[name] = best[1][1]
    data = {w: capture(w, target) for w, target in selected.items()}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:]:
        with dest.open("xb") as fp:
            fp.write(gzip.compress(raw, compresslevel=6, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("All four during-flight and quiet-control surveys reproduced.")
