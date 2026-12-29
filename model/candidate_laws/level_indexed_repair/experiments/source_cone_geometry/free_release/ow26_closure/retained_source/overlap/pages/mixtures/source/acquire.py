"""Use paid clock readings as the two independent inputs to the existing loader."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
PAGES = R["PAGES"]
LAB = run_path(str(PAGES / "acquire.py"))


def capture(width, src, panel, original):
    from continuation import advance_reserved, reserve
    from engine import Settlement

    w = panel["path"][len(panel["path"]) // 2]
    peer = panel["roster"][str(w)]["doors"][1]
    frames = {"ordinary": [], "early": []}
    pilot = {}
    ends = {}

    def source(arm, initial, receiver, interior, loc, give, words, pages):
        if arm != "00":
            return
        assert receiver == w
        start = int(initial.credit[loc(w)]), int(initial.credit[loc(peer)])
        assert start == R["initial_credits"](src, panel, arm, "both", w, peer)
        final = {}
        for mode, stream in frames.items():
            bank = initial
            if mode == "early":
                bank = give(initial, [peer])
                pilot[mode] = words(bank, initial)
            assert pages(bank, w) == pages(initial, w)
            for n in range(48):
                next_bank = give(bank, [receiver])
                pair = words(next_bank, bank)
                if mode == "ordinary" and n < 24:
                    assert pair == original["flights"][arm]["shots"][n][1]
                stream.append(pair)
                if n in (23, 47):
                    ends[mode, n] = tuple(
                        int(next_bank.credit[loc(site)]) for site in (w, peer)
                    )
                bank = next_bank
            if mode == "ordinary":
                last = give(bank, [peer])
                pilot[mode] = words(last, bank)
                bank = last
            final[mode] = bank
        for name in ("stock", "hand", "credit", "debit"):
            assert (
                getattr(final["ordinary"], name) == getattr(final["early"], name)
            ).all()

    rig = LAB["capture"](width, modes=("both",), on_launch=source)
    sequences = {}
    for mode, stream in frames.items():
        start = R["initial_credits"](src, panel, "00", "both", w, peer)
        if mode == "early":
            _, start = R["settings"]([pilot[mode]], w, peer, panel["roster"], start)
        pairs, end = R["settings"](stream[:24], w, peer, panel["roster"], start)
        later, last = R["settings"](stream[24:], w, peer, panel["roster"], end)
        assert ends[mode, 23] == end and ends[mode, 47] == last
        sequences[mode + " first"] = pairs
        sequences[mode + " next"] = later

    mesh, loc, _ = LAB["RIG"]["opening"](0, 1, width)
    homes = [2 * h + side for h in mesh.names for side in (0, 1)]
    marks = mesh.mask.copy()
    for h, label in panel["settings"]["both"]["marks"].items():
        marks[loc(int(h))] = label
    mesh = replace(mesh, mask=marks)
    hubs = src["hubs"]
    groups = src["groups"]

    def give(start, sites):
        addresses = [loc(h) for h in sites]
        bank = reserve(start, addresses)
        advance_reserved(bank, addresses)
        assert bank.settled
        return bank

    primed = give(Settlement(mesh).advance(), hubs)
    path = panel["path"]
    ix = loc(w)
    outputs = {}
    for name, sequence in sequences.items():
        outputs[name] = []
        for arm in sequence:
            source_grants = []
            for bit, donor, group in zip(arm, hubs, groups, strict=True):
                source_grants.extend([donor] * 3 if bit == "1" else group)
            assert len(source_grants) == 6
            bank = give(primed, source_grants)
            bank = give(bank, hubs)
            bank = give(bank, [h for h in panel["callers"] for _ in range(4)])
            for i in range(9):
                bank = give(
                    bank, [h for h in (path[i], path[-1 - i]) for _ in range(4)]
                )
            assert int(bank.credit[ix]) == 1
            output = []
            for slot in (0, 7):
                stamp, author = divmod(int(bank.page[ix, slot]), 1 << 32)
                assert author > 0
                output.append([homes[author - 1], stamp])
            outputs[name].append(output)
    extra_roster = {
        home: entry
        for home, entry in rig["roster"].items()
        if home not in original["roster"]
    }
    return {
        "later": frames["ordinary"][24:],
        "early": frames["early"],
        "pilot": pilot,
        "extra_roster": extra_roster,
        "outputs": outputs,
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions. --record creates a missing archive.")
    src, _, panels, controls = R["source_books"]()
    rows = {w: capture(int(w), src, panel, controls[w]) for w, panel in panels.items()}
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:]:
        with dest.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("Both independent drivers and every fresh six-grant load reproduced.")
