"""Select a charged-input control from earlier door calibration only."""

from collections import defaultdict
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from weights import instrument, response  # noqa: E402


def select():
    ids, edges, q, _, _, enrolled = instrument()
    _, _, _, w = response()
    pos = {u: i for i, u in enumerate(ids)}
    opening = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))[
        "openingHand"
    ]
    histories = {}
    for s in enrolled:
        i = pos[s]
        if not w[i].keys() <= w[0].keys():
            continue
        hand = opening.copy()
        logs = [[], []]
        for dose in range(1, 33):
            u = i
            while u < len(ids) and u not in (0, 5):
                side = hand[u]
                hand[u] = (side + 1) % 3
                dest = edges[u][side]
                if dest in (0, 5):
                    logs[int(dest == 5)].append(ids[u])
                u = dest
            if dose >= 4 and dose % 3 and logs[0]:
                histories[s, dose] = tuple(tuple(x) for x in logs)
    for both in (True, False):
        for dose in range(4, 33):
            groups = defaultdict(dict)
            for (s, n), books in histories.items():
                if n == dose and (not both or books[1]):
                    value = ((q[pos[s]] * n + 1) % 3) - 1
                    groups[books].setdefault(value, s)
            candidates = [
                (tuple(sites[k] for k in (-1, 0, 1)), books)
                for books, sites in groups.items()
                if len(sites) == 3
            ]
            if candidates:
                stations, books = min(candidates)
                return dose, stations, books
    return None


if __name__ == "__main__":
    print(select())
