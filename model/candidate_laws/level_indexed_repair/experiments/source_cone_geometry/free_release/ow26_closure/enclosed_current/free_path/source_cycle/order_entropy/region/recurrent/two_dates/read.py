"""Read both locally funded dates, replay all paid routes and test the registered tables."""

from collections import Counter
from fractions import Fraction as Q
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SCOPE = run_path(str(HERE.parent / "read.py"))
BASE = SCOPE["NATIVE_RECORDS"]
REGISTRATION = "2ea4bbcff1"


def local_dates(detector, arm):
    """Use the owner's uninterrupted journal and only its own funding log."""
    word = b"".join(bytes.fromhex(s["words"][str(detector)]) for s in arm["shots"])
    positions = sorted(
        cut for u, cut, count in arm["funding"] if u == detector and count == 1
    )
    assert len(positions) == 2 and 0 == positions[0] < positions[1]
    dates = []
    for cut in positions:
        prefix = word[:cut]
        debit = sum(v < 3 for v in prefix)
        credit = len(prefix) - debit
        assert word[cut] < 3
        dates.append((credit, debit + 1, word[cut]))
    assert dates[0][1] < dates[1][1]
    return tuple(dates)


def checked_arm(panel, start, detector, donor, arm):
    sites = panel["sites"]
    order = (
        (detector, detector) if donor == "blank" else (detector, int(donor), detector)
    )
    assert [s["payer"] for s in arm["shots"]] == list(order)
    funds = []
    roster = BASE["State"](
        dict(zip(sites, start, strict=True)),
        dict.fromkeys(sites, 1),
        dict.fromkeys(sites, 0),
        dict.fromkeys(sites, 0),
    )
    for payer, shot in zip(order, arm["shots"], strict=True):
        assert shot["units"] == shot["loss"] == 1
        funds.append((payer, roster.credit[payer] + roster.debit[payer], 1))
        roster, route = BASE["discharge"](panel, roster, shot)
        assert roster.stock == dict.fromkeys(sites, 1) and route[0][0] == payer
        assert panel["doors"][str(route[-1][0])][route[-1][1]] == panel["sink"]
    assert sorted(map(tuple, arm["funding"])) == sorted(funds)
    return local_dates(detector, arm)


def tv(a, b):
    return Q(sum(abs(a[e] - b[e]) for e in a.keys() | b.keys()), 2 * sum(a.values()))


def main():
    predicted = json.loads((HERE / "forecasts.json").read_text())
    data = SCOPE["load"](HERE / "books.json.gz")
    panels = SCOPE["load"](HERE.parents[3] / "books.json.gz")
    before = SCOPE["load"](HERE.parent / "books.json.gz")
    total = 0
    example = None
    for key, panel in sorted(panels.items()):
        transitions, _ = SCOPE["transitions"](panel, before[key])
        enrolled, _ = SCOPE["partition"](panel, transitions)
        assert {tuple(map(int, name)) for name in data[key]} == enrolled
        for i, h in enumerate(panel["sites"][1:], 1):
            forecast = predicted["probes"][str(h)]
            arms = {name: Counter() for name in forecast["counts"]}
            for name, case in sorted(data[key].items()):
                start = tuple(map(int, name))
                first = transitions[start][h]
                raw = case[str(h)]
                assert raw.keys() == arms.keys()
                for source, record in raw.items():
                    one, two = checked_arm(panel, start, h, source, record)
                    second = (
                        first if source == "blank" else transitions[first][int(source)]
                    )
                    actual = one[2], two[2]
                    assert actual == (start[i], second[i])
                    arms[source][actual] += 1
                    total += 1
                if key == "1477/0" and h == 7 and example is None:
                    local = {s: local_dates(h, record) for s, record in raw.items()}
                    if (
                        local["0"][1][2] != local["33"][1][2]
                        and local["33"][1][2] == local["blank"][1][2]
                    ):
                        example = dict(
                            setting=name,
                            source=local["0"],
                            matched=local["33"],
                            blank=local["blank"],
                        )
            for source, seen in arms.items():
                table = [[seen[x, y] for y in range(3)] for x in range(3)]
                assert sum(seen.values()) == 54 and table == forecast["counts"][source]
                assert (
                    list(map(sum, table))
                    == list(map(sum, zip(*table, strict=True)))
                    == forecast["eachDate"]
                )
            others = [str(u) for u in panel["sites"][1:] if u != h]
            assert arms[others[0]] == arms[others[1]]
            assert (
                tv(arms["0"], arms["blank"])
                == Q(forecast["sourceVsBlankTV"])
                == Q(25, 54)
            )
            assert (
                tv(arms["0"], arms[others[0]])
                == Q(forecast["sourceVsMatchedTV"])
                == Q(8, 27)
            )
            # A particular detector reading: both locally funded probes use
            # the same door. The other donors and blank never give such a pair.
            for source, row in arms.items():
                assert sum(row[j, j] for j in range(3)) == (2 if source == "0" else 0)
    assert sorted(data) == sorted(panels) == predicted["predictedPanels"]
    assert total == 2592 and example
    print("Example with (local credit, local issue ordinal, first door)", example)
    print(
        f"All {total} continuous observations match {REGISTRATION}. Equal marginals; source vs matched joint TV = 8/27."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required.")
    main()
