"""Replay four named contacts and the settled-grant cut on the held preparation."""

from argparse import ArgumentParser
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
EXCHANGE = HERE.parent
FREE = EXCHANGE.parents[1]
lab = run_path(str(FREE / "read.py"))
KEY = "1503/11"


def measure():
    flights = lab["load"](FREE / "held-books.json.gz")[KEY]["flights"]
    sites = lab["site_books"](1503, 11)
    reader = lab["Reader"](sites)
    source = []
    links = []
    sink_tickets = []
    stamps = []
    for grant, words in enumerate(flights[:14], 1):
        path, legs = reader.read(words, 47)
        assert path[-1] not in sites and legs[-1][2] is None
        if 6 <= grant <= 13:
            sink_tickets.append([grant, list(legs[-1][0])])
        for index, (ticket, issue, receipt) in enumerate(legs):
            if receipt and receipt[0] == 0 and 1922 <= receipt[2] <= 1923:
                source.append([grant, list(ticket), list(receipt)])
            if grant == 13 and receipt and receipt[0] == 47 and receipt[2] == 1852:
                cut = index + 1
                itinerary = path[cut : cut + 13]
                assert itinerary == [47, 30, 47, 26, 13, 4, 15, 30, 51, 76, 101, 70, 47]
                for j in (0, 2, 3, 7):
                    paid, sent, arrived = legs[cut + j]
                    links.append(
                        dict(ticket=list(paid), issue=list(sent), receipt=list(arrived))
                    )
                stamps = [list(legs[cut + j][2]) for j in (1, 11)]

    assert [row["ticket"] for row in links] == [
        [47, 1, 623],
        [47, 2, 623],
        [26, 2, 639],
        [30, 2, 613],
    ]
    assert source == [
        [6, [3, 2, 648], [0, 3846, 1922]],
        [14, [7, 0, 641], [0, 3848, 1923]],
    ]
    assert stamps == [[47, 3721, 1853], [47, 3723, 1854]]
    fronts = lab["load"](EXCHANGE / "fronts-1503.json.gz")["11"]
    start0, start47 = fronts["limits"][0]
    assert fronts["fronts"][1][1853 - start47 - 1] >= 1922
    assert fronts["fronts"][0][1923 - start0 - 1] >= 1854

    # A cut follows the collector's terminal leg, before the next grant.
    # Check on the actual named events which gaps a postponement would alter.
    for cut_grant, _ in sink_tickets:

        def extra_duration(left, right):
            return int(right > cut_grant) - int(left > cut_grant)

        assert extra_duration(6, 14) == 1 and extra_duration(13, 13) == 0

    return dict(
        source=source,
        faceReceipts=stamps,
        fourLinks=links,
        grantEndTickets=sink_tickets,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    result = json.dumps(measure(), indent=2) + "\n"
    archive = HERE / "receipts.json"
    if args.record:
        archive.write_text(result)
    assert archive.read_text() == result
    print(
        "Verified four bilateral contacts and eight inter-grant cuts between 0's two receipts."
    )
