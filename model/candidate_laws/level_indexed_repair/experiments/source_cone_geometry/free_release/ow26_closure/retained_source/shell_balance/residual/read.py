"""Check the position of the excess work and the held W return from bilateral receipts."""

import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
flight = run_path(str(HERE.parent / "marker_flights/read.py"))["flight"]


def load(file):
    return json.loads(gzip.decompress((HERE / file).read_bytes()))


def route(data, src, shot):
    return flight(src, shot, data["roster"], data["collectors"])


def price(roster, home, reading):
    cost, debit, credit = reading
    assert len(debit) == len(credit) == 2 and cost in (1, 2)
    outgoing, incoming = int(debit, 16), int(credit, 16)
    assert outgoing % 8 < 3 and 3 <= incoming % 8 < 6 and outgoing >> 3 == incoming >> 3
    paid = roster[str(home)]["doors"][outgoing % 8]
    assert roster[str(paid)]["incoming"][incoming % 8 - 3] == home
    return cost


def check():
    data = load("books.json.gz")
    actual = load("landmarks.json.gz")
    w = data["w"]
    assert actual["w"] == w and data["source"] == actual["source"]
    _, b, c = data["source"]
    assert data["collectors"] == [] and len(data["rows"]) == 29
    positions = []
    for row in data["rows"]:
        endpoints = {}
        for arm, source in (("01", b), ("02", c)):
            edges = route(data, source, row["late"][arm])
            endpoints[arm] = edges[-1][1] if edges else source
        for arm, panel in row["prices"].items():
            assert set(panel) == {str(u) for u in endpoints.values()}
            for home, job in panel.items():
                forecast = 1 if int(home) == endpoints.get(arm) else 2
                assert price(data["roster"], int(home), job) == forecast
        positions.append(endpoints)
    split = [idx for idx, pos in enumerate(positions) if pos["01"] != pos["02"]]
    assert split == [0, 1, 2, 4, 20, 21]
    assert positions[19] == {"01": 36, "02": 36}
    print(
        "58 predictions. The excesses occupy the same home on 23 of 29 cuts; both are at 36 before W's sixteenth call."
    )
    for arm, series in data["rows"][19]["controls"].items():
        assert series["early"] == series["late"]
        for item in series.values():
            assert price(data["roster"], 36, item["before"][0]) == 1
            assert price(data["roster"], 36, item["after"][0]) == 1
        assert series["early"]["clock"] == [26, 27]
        for mode, marks in (
            ("plain", 0),
            ("tag", 18 if arm == "01" else 22),
            ("swap", 20 if arm == "01" else 22),
        ):
            record = actual["rows"][arm]
            pair = record["trials"]
            assert pair["original"][mode] == pair["altered"][mode]
            edges = route(actual, w, pair["original"][mode])
            assert not any(v == 36 for _, v, _ in edges)
            ((hop, payer, word),) = [
                (j, u, tag) for j, (u, v, tag) in enumerate(edges, 1) if v == w
            ]
            assert (
                word == marks
                and str(payer).endswith("788105")
                and record["clock"] == 26
            )
            assert hop == (38 if arm == "01" else 76) and edges[9][0] == 27
            pilot = route(actual, 27, record["door"])
            assert pilot[0][:2] == edges[9][:2] == (27, 10 if arm == "01" else 30)
            if mode == "plain":
                assert pair["original"][mode] == series["early"]["words"]
                assert edges[-1][1] == positions[20][arm]
    direct = data["rows"][19]["controls"]["01"]["direct"]["words"]
    assert direct == data["rows"][19]["controls"]["02"]["direct"]["words"]
    for mode in ("plain", "tag", "swap"):
        base = actual["rows"]["0"]["trials"]
        short = route(actual, w, base["original"][mode])
        longer = route(actual, w, base["altered"][mode])
        assert len(short) == 30 and short == longer[:-1] and short[-1][1] == 36
        assert longer[-1][0] == 36 and str(longer[-1][1]).endswith("788099")
        assert longer[-1][2] == (0 if mode == "plain" else 24)
    assert actual["rows"]["0"]["trials"]["altered"]["plain"] == direct
    print(
        "W27 carries B or B+C. Withheld work at 36 leaves both echoes unchanged; the positive control stops at 36 or makes one more payment."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
