"""Check the 18 openings and all three possible initial directions at Y."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "triples.py"))
L = run_path(str(HERE / "read.py"))
Y, IN, D = L["Y"], L["IN"], L["DELIVERY"]


def main():
    data = L["load"](HERE / "direct.json.gz")
    roster = data["roster"]
    for u, (doors, payers) in roster.items():
        assert tuple(doors) == L["chart"](int(u)) and tuple(payers) == L["incoming"](
            int(u)
        )
    observed = {}
    first = Counter()
    for prices, trials in data["rows"]:
        cold = L["priced"](prices, roster)
        assert len(cold) == 30 and all(n == int(u != Y) for u, (n, h) in cold.items())
        assert L["chart"](D)[cold[D][1]] == Y
        key = tuple(sorted((u, h) for u, (n, h) in cold.items() if u not in (Y, D)))
        side = cold[Y][1]
        settings = observed.setdefault(key, {})
        assert side not in settings
        catches = []
        for i, (src, (initial, reply)) in enumerate(zip(L["S"], trials, strict=True)):
            launch = L["route"](initial, src)
            assert len(launch) == 16 and launch[-2:] == [IN, Y] and launch.count(Y) == 1
            assert D not in launch
            caught = L["follow"](cold, launch)
            # Repeat the radius test from paired scientific receipts.
            ledger = {src: L["Q"][src]} if src in L["Q"] else {}
            for u, v in zip(launch, launch[1:]):
                w = L["Q"].get(v, 0)
                L["add"](ledger, u, -w)
                L["add"](ledger, v, w)
                assert ledger.keys() <= L["P"]["ball"](v, 4)
            assert ledger == L["changes"](cold, caught)
            catches.append(initial)
            shot = L["route"](reply, D)
            assert shot[:2] == [D, Y]
            if side == 1:
                assert tuple(shot[1:]) == T["post"](launch, dict(key))
                hits = set(shot) & set(L["OUTS"])
                assert hits == {L["OUTS"][i]}
                (detector,) = hits
                assert detector not in launch
                first[i, shot.index(detector) - 1] += 1
            elif side == 0:
                assert shot == [D, Y, 32674328]
            else:
                assert shot == [D, Y, D, 32676871]
        settings[side] = catches
    assert sorted(observed) == T["main"]()
    assert all(s[0] == s[1] == s[2] for s in observed.values())
    assert first == {(0, 5): 18, (1, 7): 14, (1, 11): 4, (2, 7): 18}
    assert not L["Q"].get(Y) and not any(L["Q"].get(v) for v in L["chart"](Y))
    print(
        "Every calibrated guide passed its held pulse test. Either other Y door erases the split."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
