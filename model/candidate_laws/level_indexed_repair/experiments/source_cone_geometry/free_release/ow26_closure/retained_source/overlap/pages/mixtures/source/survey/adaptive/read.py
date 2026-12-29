"""Verify source receipts, the full mechanical comparison, and the timing controls."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PAGES = HERE.parents[3]
PAGE = run_path(str(PAGES / "read.py"))
LOAD = PAGE["load"]
ARMS = ("00", "01", "10", "11")


def instrument(initial, roster):
    reader = PAGE["Reader"](initial, roster)
    return reader


def replay(width, row, panel, src, driver):
    count = len(row["homes"])
    assert count == {"3": 160, "5": 250}[width] and sum(row["active"]) == count
    w = panel["path"][len(panel["path"]) // 2]
    # This witness was identified on collar 3 before checking collar 5.
    z = next(h for h in row["homes"] if str(h).endswith("152135"))
    roster = row["roster"]
    beam_peer = roster["1"]["incoming"][1]
    for cut, data in row["signatures"].items():
        entries = data["projected"]
        for key in ("stock", "hand", "mask"):
            baseline = entries["00"][key]
            assert len(baseline) == count + 1 and all(
                e[key] == baseline for e in entries.values()
            )
        assert all(not e["pending"] for e in entries.values())
        lanes = [entries[a]["progress"][0] % 2 for a in ARMS]
        idle = {e["progress"][1] for e in entries.values()}
        assert len(idle) == 1
        if cut == "formation":
            assert lanes == [0, 1, 1, 1]
        else:
            assert len(set(lanes)) == 1
        if cut == "first":
            assert idle == {0}
            affected = data["changed"]
            assert len(affected["compact_prefix"]) == 8
            assert set(affected["credit"]) == set(sum(src["groups"], []))
            assert set(affected["debit"]) == set(affected["sent"]) == set(src["hubs"])
            assert len(affected["page"]) == {"3": 74, "5": 87}[width]
            assert len(affected["known"]) == {"3": 42, "5": 52}[width]
    probes = {}
    for arm in ARMS:
        data = panel["settings"]["both"]
        report = data["arms"][arm]
        reader = instrument(data["marks"], roster)
        reader.follow(src["cases"][arm]["pre"])
        assert not reader.credit[1] and not reader.history[1]
        # Each science and pilot exposure starts from its own source copy.
        for key, frames in row["early"][arm].items():
            branch = instrument(data["marks"], roster)
            branch.follow(src["cases"][arm]["pre"])
            for frame in frames:
                branch.follow(frame)
        early = row["early"][arm]
        assert early["pilot last"][0] == early["both"][0]
        assert (
            set(early["pilot first"][0]) == set(early["pilot last"][1]) == {"3", "24"}
        )
        assert early["pilot first"][0] == early["pilot last"][1]
        assert set(early["pilot first"][0]).isdisjoint(early["both"][0])
        assert bytes.fromhex(early["pilot first"][0]["3"])[0] % 8 < 3
        assert bytes.fromhex(early["pilot first"][0]["24"])[0] % 8 >= 3

        def obs(frame):
            return tuple(x % 8 for x in bytes.fromhex(frame["1"]))

        same = (4, 2, 0, 5, 1)
        assert obs(early["both"][0]) == (same if arm == "00" else (2, 4, 0, 5, 1))
        assert obs(early["pilot first"][1]) == same
        assert obs(early["one"][0]) == (2, 4, 0, 5, 1)
        assert obs(early["peer"][0]) == (4, 2, 5, 0)
        assert str(beam_peer) in early["both"][0]
        reader.follow(src["cases"][arm]["probe"])
        reader.follow(report["call"])
        for phase in report["stages"][:8]:
            reader.follow(phase["words"])
        assert reader.credit[w] == 0
        stage9 = report["stages"][8]["words"]
        prefix = row["stages"][arm]["to_first"]
        rest = row["stages"][arm]["rest"]
        assert {
            h: prefix.get(h, "") + rest.get(h, "") for h in prefix.keys() | rest.keys()
        } == stage9
        reader.follow(prefix)
        assert reader.credit[w] == 1
        first = reader.snapshot(w)[1]
        assert "".join(str(stamp - 1) for _, stamp in first) == arm
        assert reader.snapshot(z) == [0, [None, None]] and not reader.history[z]
        assert str(w) not in rest
        reader.follow(rest)
        payer, reading = reader.history[z][0]
        assert str(payer).endswith("152128") and reading[0] == 1
        assert reading[1] == [[7, first[0][1]], first[1]]
        assert reader.credit[z] == 1
        for key, shot in row["feedback"][arm].items():
            another = instrument(data["marks"], roster)
            for frame in (
                src["cases"][arm]["pre"],
                src["cases"][arm]["probe"],
                report["call"],
                *(stage["words"] for stage in report["stages"][:8]),
                prefix,
                shot["first"],
                shot["next"],
            ):
                another.follow(frame)
            fresh = next(
                op % 8 for op in bytes.fromhex(shot["first"][str(w)]) if op % 8 >= 3
            )
            assert (fresh, shot["next_budget"]) == ((5, 2) if key == "2" else (4, 1))
            assert probes.setdefault(key, shot) == shot
    for phase in ("first", "next"):
        counts = {}
        for mode in ("ordinary", "early"):
            pages = driver[width]["outputs"][mode + " " + phase]
            n = Counter("".join(str(stamp - 1) for _, stamp in rec) for rec in pages)
            counts[mode] = [n["00"], len(pages)]
        print(width, phase, "formation receive-first counts", counts)
    print(
        width,
        count,
        "working homes agree mechanically at W's first receipt; both subsequent adaptive programmes tie.",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    src = LOAD(PAGES.parent / "books.json.gz")["2"]
    panels = LOAD(PAGES / "books.json.gz")
    driver = LOAD(HERE.parents[1] / "books.json.gz")
    for width, row in LOAD(HERE / "books.json.gz").items():
        replay(width, row, panels[width], src, driver)
