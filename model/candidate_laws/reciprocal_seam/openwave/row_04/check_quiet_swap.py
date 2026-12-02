"""Check receiver 0's compact release records with Python's standard library."""

import argparse
import csv
from itertools import combinations
from pathlib import Path


def check(condition, message):
    if not condition:
        raise ValueError(message)


def scan(rows, arm):
    words = {}
    for address, row in rows.items():
        readings = [row[f"{arm}_{axis}"] for axis in "XYZ"]
        check(all(len(s) == 13 and set(s) <= {"-", ".", "+"} for s in readings), "Invalid sign panel")
        words[address] = "".join(readings)
    # A blank is an outside-weak result and can never confirm an opposite sign.
    opposite = str.maketrans("+-", "-+")
    return {(a, b) for a, b in combinations(sorted(words), 2)
            if "." not in words[a] and words[a].translate(opposite) == words[b]}


def open_contacts(rows):
    contacts = {}
    for site, row in rows.items():
        record = {}
        for slot in range(3):
            neighbor, byte, depth = row[f"contact_{slot}"].split("/")
            record[int(neighbor)] = (int(byte, 16), int(depth))
        check(len(record) == 3, "Repeated gateway")
        contacts[site] = record
    services = []
    births = {}
    for a, peers in contacts.items():
        for b, (byte, depth) in peers.items():
            guard, own, other = byte >> 4, byte & 3, (byte >> 2) & 3
            if not depth:
                check(guard == 3, "Refusal missing")
                continue
            check(guard == int({own, other} == {0, 2}), "Wrong material decision")
            check(contacts[b][a] == ((guard << 4) | (own << 2) | other, depth),
                  "Enrolled observers disagree on their contact")
            if a < b:
                services.append((depth, a, b, own, other))
                if guard:
                    births[a, b] = [sum(t > depth for _, t in contacts[end].values()) for end in (a, b)]
    return contacts, sorted(services), births


def verify(folder):
    with (folder / "quiet-swap-readings.tsv").open() as source:
        records = list(csv.DictReader(source, delimiter="\t"))
    rows = {int(row["address"]): row for row in records}
    check(len(rows) == len(records), "Repeated address")

    # Look for correlations before opening the three primary receipt columns.
    restored = scan(rows, "restore")
    swapped = scan(rows, "swap")
    product = scan(rows, "product")
    contacts, services, births = open_contacts(rows)
    check(restored == set(births), "Restored readings miss or add a formation")
    stocks = {site: site for site in rows}
    for _, a, b, own, other in services:
        if own == other == 1:
            stocks[a], stocks[b] = stocks[b], stocks[a]
    location = {stock: site for site, stock in stocks.items()}
    predicted = {tuple(sorted((location[a], location[b]))) for a, b in births}
    check(swapped == predicted, "Swapped readings differ from transported pairs")
    adjacent = {pair for pair in swapped if pair[1] in contacts[pair[0]]}
    bilateral = {pair for pair, later in births.items() if min(later) >= 1}
    longest = {pair for pair, later in births.items() if later == [2, 2]}
    result = (len(rows), len(restored), len(swapped), len(product), len(adjacent),
              len(swapped & restored), len(swapped & bilateral), len(bilateral),
              len(swapped & longest), len(longest))
    check(result == (317, 20, 20, 0, 5, 5, 0, 9, 0, 3), f"Unexpected result {result}")
    print(f"{len(rows)} stations. Pairs found: restore {len(restored)}, swap {len(swapped)}, "
          f"product {len(product)}. After exchange, {len(adjacent)} adjacent, "
          f"{len(swapped & restored)} on original edges, {len(swapped & bilateral)}/{len(bilateral)} "
          f"on original edges with bilateral follow-up, {len(swapped & longest)}/{len(longest)} "
          "with two later services per end.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", nargs="?", type=Path, default=Path(__file__).resolve().parent)
    verify(parser.parse_args().folder)
