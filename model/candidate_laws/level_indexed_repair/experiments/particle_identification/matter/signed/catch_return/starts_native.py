"""Reacquire starts within the optical flight and check their complete paid books."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CATCH = HERE.parents[2] / "photon/charged_target/converted_pair"
rig = run_path(str(CATCH / "catch_origin.py"))
lab, drive, x, d = (rig[k] for k in ("LAB", "DRIVE", "X", "D"))
read = run_path(str(HERE / "starts.py"))


def mount(width, sense):
    mesh, ids, starts = drive["mount"](width, sense, "blank", "V-first")
    assert not starts
    hand = mesh.hand.copy()
    hand[ids[d]] = lab["peers"](d).index(x)
    cold = lab["SP"]["Settlement"](replace(mesh, hand=hand)).advance()
    assert cold.settled and not lab["book"](cold) and not cold.mask.any()
    return cold, ids


def perform(cold, ids, station, prior):
    bank = lab["reserve"](cold, [ids[station]])
    lab["admit"](bank, [ids[station]])
    assert bank.settled
    after = lab["book"](bank)
    assert all(after[u].startswith(w) for u, w in prior.items())
    delta = {u: w[len(prior.get(u, "")):] for u, w in after.items() if w != prior.get(u, "")}
    return bank, after, delta


def replay(width, sense):
    instrument = read["common_readers"]()
    cold, ids = mount(width, sense)
    path, row = read["guide"](sense)
    menu = path[:-6]
    n = len(menu)
    starts = (0, 1, 77, n // 2, n - 2, n - 1, n, n + 1)
    for i in starts:
        bank, books, _ = perform(cold, ids, path[i], {})
        assert books == read["bilateral"](path[i:])
        _, final, extra = perform(bank, ids, x, books)
        reference = row if i <= n else read["rows"][f"{sense}/B"]
        assert {str(u): w for u, w in extra.items()} == reference["suffix"]
        local = {str(u): books.get(u, "") for u in rig["WATCH"]}
        closed = {str(u): final.get(u, "") for u in rig["WATCH"]}
        if i < n:
            assert local == row["capture"] and closed == row["final"]
            assert read["locate"](menu, final)[0] == path[i]
            assert read["locate_unknown"](instrument, final)[0] == path[i]
        elif i == n:
            fork = str(path[i])
            assert row["capture"][fork] == "0500" and local[fork] == "00"
            assert {u for u in local if local[u] != row["capture"][u]} == {fork}
            assert {u for u in closed if closed[u] != row["final"][u]} == {fork}
        else:
            assert extra and local == reference["capture"] and closed == reference["final"]
            assert reference["suffix"] != row["suffix"]
    print(f"Width {width}, circulation {sense}, eight full capture and challenge pairs.", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for width in (3, 4):
        for sense in (-1, 1):
            replay(width, sense)
