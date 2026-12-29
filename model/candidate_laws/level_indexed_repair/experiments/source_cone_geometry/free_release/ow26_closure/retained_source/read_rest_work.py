"""Compute the replacement price from the grants and two-ended local books."""

from collections import Counter
import gzip
from itertools import combinations
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def unpack(path):
    return json.loads(gzip.decompress((HERE / path).read_bytes()))


def ledger(rosters, admissions, panels):
    stock, hand, ins, outs = Counter(admissions), Counter(), Counter(), Counter()
    for panel in panels:
        for key, raw in panel.items():
            h = int(key)
            for word in bytes.fromhex(raw):
                assert 0 <= word < 6
                if word < 3:
                    hand[h] += 1
                    stock[h] -= 1
                    outs[h, rosters[key]["doors"][word]] += 1
                else:
                    stock[h] += 1
                    ins[rosters[key]["incoming"][word - 3], h] += 1
    assert ins == outs
    return stock, {k: q % 3 for k, q in hand.items() if q % 3}, ins


def check():
    old, new = unpack("books.json.gz")["collars"], unpack("rest-work-books.json.gz")
    assert set(new) == set(old) == {"1", "2"}
    for width, collar in old.items():
        rows, roster, sites = collar["rows"], collar["rosters"], collar["targets"][0]
        standard = rows["paid/0"]
        best_stock, best_doors, best_in = ledger(
            roster, [2, 2, 2, 0], [standard["source"], standard["cases"]["0"]["flight"]]
        )
        assert best_in[25, 12] == 1 and best_stock.total() == 4
        blank = rows["blank/0"]["cases"]["0"]["flight"]
        all_bids = [list(t) for n in range(4) for t in combinations(sites, n)]
        for offer, shot in zip(all_bids, new[width], strict=True):
            assert shot["bids"] == offer
            stocks, doors, tickets = ledger(
                roster, [0, *offer], [blank, shot["tickets"]]
            )
            agrees = stocks == best_stock and doors == best_doors
            assert agrees == shot["working_registers_match"] == (len(offer) == 3)
            pays = int(7 in offer and 25 in offer)
            assert tickets[25, 12] == pays == shot["paid_to_12"]
            _, _, probe = ledger(roster, [sites[2]], [shot["third_home_challenge"]])
            assert probe == (
                Counter({(sites[2], 2): 1}) if sites[2] in offer else Counter()
            )
        print(
            f"Collar {width}: two bids buy the hit; three recover the full paid work endpoint."
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
