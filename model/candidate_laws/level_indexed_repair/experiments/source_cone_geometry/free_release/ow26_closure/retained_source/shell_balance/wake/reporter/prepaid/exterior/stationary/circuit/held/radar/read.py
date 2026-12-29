"""Follow both ends of the marked radar pulse and certify source prices at its return."""

from collections import namedtuple
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
EXTERIOR = HERE.parents[3]
ORIGINAL = run_path(str(EXTERIOR / "read.py"))
end_ancestors = run_path(str(EXTERIOR / "stationary/exchange/read.py"))["end_ancestors"]
Reading = namedtuple(
    "Reading", "sent returned ticks dwell before_return intervening reflector"
)


def archive(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def observe(panel, roster, source_homes, prices, target, offset):
    local, _, marks = ORIGINAL["ordered_tickets"](panel["words"], roster)
    assert set(marks.values()) <= {0, 2, 6}
    home, away = local[20], local.get(target, [])
    assert home[0] == (23, 20, 1) and not marks[home[0]]
    assert panel["cuts"]["launch"] == 1
    sent = next((t for t in home if t[:2] == (20, target)), None)
    if sent:
        assert marks[sent] == 2
        cut = panel["cuts"]["turn"]
        assert sent in away[:cut] and not any(marks[t] & 4 for t in away[:cut])
        assert all(marks[t] & 4 for t in away[cut:] if t[0] == target)
    else:
        assert "turn" not in panel["cuts"] and 6 not in marks.values()
    reply = next((t for t in home if t[:2] == (target, 20) and marks[t] == 6), None)
    ancestors = end_ancestors(local)
    retained = True
    for src, initial in zip(source_homes, prices):
        after = ORIGINAL["quote"](panel["after"], src, roster)
        first = next((t for t in local.get(src, []) if t[1] == src), None)
        assert after == (1 if initial == 1 or first else 2)
        if initial == 2 and first and reply:
            retained = retained and (20, reply) in ancestors[src, first]
    if not reply:
        return Reading(sent, None, None, None, None, (), ())
    assert (target, sent) in ancestors[target, reply]
    assert (20, sent) in ancestors[20, reply]
    i, j = home.index(sent), home.index(reply)
    t0 = offset + sum(t[1] == 20 for t in home[: i + 1])
    t1 = offset + sum(t[1] == 20 for t in home[: j + 1])
    intervening = tuple(t for t in home[i + 1 : j] if t[1] == 20)
    turn = away[away.index(sent) + 1 : away.index(reply)]
    return Reading(
        sent,
        reply,
        (t0, t1),
        sum(t[1] == target for t in turn),
        retained,
        intervening,
        tuple(turn),
    )


def main():
    data = archive(HERE / "books.json.gz")
    ext = archive(EXTERIOR / "books.json.gz")
    guide = archive(HERE.parents[1] / "priority/books.json.gz")
    chart = data["roster"]
    sources = data["sourceHomes"]
    trials = {}
    for name, row in data["rows"].items():
        donor = ext["donors"][1 if name == "C3" else 0]
        previous = ext["rows"][str(donor)]["trials"]["0" if name == "blank" else "3"]
        assert row["before"] == previous["before"]
        offset = row["openingTick20"]
        assert offset == previous["start"]["20"] == int(name == "B3")
        prices = tuple(ORIGINAL["quote"](row["before"], h, chart) for h in sources)
        assert prices == {"B3": (1, 2), "C3": (2, 1), "blank": (2, 2)}[name]
        for label, arms in row["targets"].items():
            target = int(label)
            for program, panel in arms.items():
                clear = {
                    h: bytes(w % 8 for w in bytes.fromhex(value)).hex()
                    for h, value in panel["words"].items()
                }
                if program == "ordinary":
                    assert clear == previous["plain"]["words"]
                correspond = {
                    "early113": "at113",
                    "late113": "later113",
                    "sham23": "at23",
                }.get(program)
                if correspond and name != "blank":
                    assert (
                        clear
                        == guide["rows"][name]["arms"][correspond]["plain"]["words"]
                    )
                if correspond:
                    assert panel["grants"] == 7
                trials[name, target, program] = observe(
                    panel, chart, sources, prices, target, offset
                )
            same = trials[name, target, "steer"]
            assert arms["steer"]["grants"] == arms["immediate"]["grants"] == 10
            if target == 23:
                assert same.sent == (20, 23, 1) and same.returned == (23, 20, 2)
                assert (
                    same.ticks == (offset + 1, offset + 2)
                    and same.dwell == 0
                    and same.before_return
                )
                print(
                    f"{name} fixed 23, 20's ticks {same.ticks}, retained source prices {prices}."
                )
    for p in ("ordinary", "early113", "late113", "sham23", "reply1", "reply2"):
        echo = trials["B3", 23, p]
        assert echo.sent == (20, 23, 1) and echo.returned == (23, 20, 2)
        assert echo.ticks == (2, 3) and echo.before_return and not echo.intervening
        assert echo.dwell == (1 if p in ("ordinary", "early113", "late113") else 0)
    for arm in ("C3", "blank"):
        for p in ("ordinary", "early113", "late113", "sham23", "reply1"):
            absent = trials[arm, 115, p]
            assert absent.sent == (20, 115, 1) and absent.returned is None
        minimal = trials[arm, 115, "reply2"]
        assert minimal.ticks == (1, 2) and minimal.dwell == 0 and minimal.before_return
        held, early = (trials[arm, 115, p] for p in ("steer", "immediate"))
        assert held.sent == early.sent == (20, 115, 1)
        assert held.returned == early.returned == (115, 20, 1)
        assert held.ticks == (1, 2) and early.ticks == (1, 3)
        assert held.before_return and early.before_return
        assert held.dwell == early.dwell == 0
        assert held.reflector == early.reflector == ((115, 124, 1), (115, 118, 1))
        assert held.intervening == () and early.intervening == ((27, 20, 1),)
        arms = data["rows"][arm]["targets"]["115"]
        assert (
            arms["steer"]["cuts"]["fuel"] == 3
            and arms["immediate"]["cuts"]["fuel"] == 1
        )
        assert arms["steer"]["cuts"]["reply"] == arms["immediate"]["cuts"]["reply"] == 1
        print(
            f"{arm} fixed 115, held {held.ticks}, early {early.ticks}; 27 supplies the extra tick."
        )
    print(
        "B3 ordinary and sham return the same 23 ticket after one and zero turnaround receipts."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
