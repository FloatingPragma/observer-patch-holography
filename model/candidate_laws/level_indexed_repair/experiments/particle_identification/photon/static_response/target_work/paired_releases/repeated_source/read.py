"""Read the six local work prices. Match each successful payment at both ends."""

from collections import deque
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
IDENTIFY = run_path(str(HERE / "identify.py"))
F = IDENTIFY["F"]


def read_chart():
    chart = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    sites = chart["sites"]
    doors, inlets = [], []
    for site in sites:
        out, inc = chart["chart"][str(site)]
        doors.append(out)
        inlets.append(inc)
    return sites, doors, inlets


def read_panels(opening, steps, panels, chart, rim_opening=(0,) * 6):
    sites, doors, inlets = chart
    stock = [1] * 12 + [0] * 12
    hands = [*F["HANDS"][opening], *rim_opening, *([0] * 12)]
    shadow = tuple(hands[:6])
    measured = []
    for t, (sources, panel) in enumerate(zip(steps, panels, strict=True)):
        for j in sources:
            stock[j] += 1
        queues = [
            deque(bytes.fromhex(panel["flight"].get(str(j), ""))) for j in range(24)
        ]
        # Consume the actual bilateral entries in a linear extension of local orders.
        while any(queues):
            for j in range(6):
                if not queues[j] or queues[j][0] >= 3:
                    continue
                door = queues[j][0]
                k = sites.index(doors[j][door])
                inlet = 3 + inlets[k].index(sites[j])
                if queues[k] and queues[k][0] == inlet:
                    assert hands[j] == door and stock[j] >= 2
                    stock[j] -= 1
                    stock[k] += 1
                    queues[j].popleft()
                    queues[k].popleft()
                    hands[j] = (door + 1) % 3
                    break
            else:
                raise AssertionError("Inconsistent flight notebooks")
        assert stock[:6] == [1] * 6
        shadow, exits = F["send"](shadow, sources)
        assert tuple(hands[:6]) == shadow
        # After commissioning the six previous test payments supplied a unit
        # at every ring site. Its six exits provide the measured blank level.
        arrivals = [exits.count(j) + int(t != 0) for j in range(6)]
        assert stock[6:12] == [1 + n for n in arrivals]
        expected = [bytearray() for _ in sites]
        prices = []
        for j, attempts in enumerate(panel["turns"], 6):
            assert attempts.count(0) == 3
            for status in attempts:
                if stock[j] == 1:
                    assert status == 8
                    stock[j] += 1
                    continue
                assert status == 0 and stock[j] >= 2
                k = sites.index(doors[j][hands[j]])
                expected[j].append(hands[j])
                expected[k].append(3 + inlets[k].index(sites[j]))
                stock[j] -= 1
                stock[k] += 1
                hands[j] = (hands[j] + 1) % 3
            assert attempts[-1] == 0
            prices.append(attempts.count(8))
        assert panel["payment"] == {
            str(j): w.hex() for j, w in enumerate(expected) if w
        }
        assert prices == [3 - n for n in arrivals]
        assert stock == [2] * 6 + [1] * 6 + [t + 1] * 12
        if t:
            measured.append(tuple(prices))
    return measured


def audit():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    chart = read_chart()
    tables = IDENTIFY["audit"]()
    decoded = {
        label: read_panels(run["opening"], run["sources"], run["panels"], chart)
        for label, run in data.items()
    }
    assert decoded["blank"] == [(2,) * 6] * 5
    # Give the classifier only the five vectors of six measured grants.
    for pair in IDENTIFY["PAIRS"]:
        words = tuple(decoded[f"held-{pair[0]}{pair[1]}"])
        assert {p for _, p in tables[5][words]} == {pair}
    assert decoded["four-0"][:4] == decoded["four-1"][:4]
    assert decoded["four-0"][4] != decoded["four-1"][4]
    assert decoded["changed"] == decoded["fixed"]
    assert (
        decoded["fixed"]
        and data["fixed"]["sources"][-1] != data["changed"]["sources"][-1]
    )

    def free(words):
        return [t for t, prices in enumerate(words, 1) if 0 in prices]

    assert free(decoded["last"][1::2]) == [76]
    assert not free(decoded["split"][1::2]) and not free(decoded["silent"])
    assert F["audit"]()[:2] == ((610, 0), (2, 0))
    return decoded


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    records = audit()
    print(
        "All 21 fixed source pairs identified. Four-round and changing-source controls matched."
    )
    print("Fifth prices:", records["four-0"][-1], records["four-1"][-1])
