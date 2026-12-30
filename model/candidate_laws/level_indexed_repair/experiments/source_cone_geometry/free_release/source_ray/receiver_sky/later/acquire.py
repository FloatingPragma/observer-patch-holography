"""Release one unit into a silently funded disk on the unchanged native law."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE.parents[1] / "acquire.py"))
READER = run_path(str(HERE / "read.py"))
ARMS = READER["ARMS"]
OLD = SOURCE["MOTION"]["load"](HERE.parents[1] / "transparent.json.gz")


def acquire(width, equal_occupancy=False):
    from continuation import advance_reserved, reserve

    original = OLD[str(width)]
    sources = set(original["sources"])
    addresses = {int(h) % 1000000: int(h) for h in original["roster"]}
    forks = {addresses[788058], addresses[788051]}
    emitters = [addresses[h] for h in (788132, 8, 15, 788043)]
    vacancies = {r: [] for r in (4, 7)}

    def price(opening, pairs, loc, register, words, clock, bids):
        reach = set(forks)
        for step in range(1, 8):
            reach |= {v for h in reach for v in register(h)["doors"] if v is not None}
            if step in vacancies:
                candidates = sorted(
                    h for h in reach - sources if opening.stock[loc(h)] == 0
                )
                vacancies[step].append(set(candidates))
        return {}

    SOURCE["MOUNT"](width, continuation=price, pending_at_20=False)
    grants = {r: sorted(set.intersection(*sets)) for r, sets in vacancies.items()}
    arms = iter(ARMS)

    def expose(opening, pairs, loc, register, words, clock, bids):
        arm = next(arms)
        original_bids = bids(opening)
        result = {}
        for r, common in grants.items():
            contacts = (
                sorted(vacancies[r][ARMS.index(arm)]) if equal_occupancy else common
            )
            fund = [loc(h) for h in contacts]
            quiet = reserve(opening, fund)
            advance_reserved(quiet, fund)
            assert quiet.settled and not words(opening, quiet)
            assert bids(quiet) == original_bids
            shots = {}
            for h in emitters:
                i = loc(h)
                negative = reserve(quiet, [])
                negative.mask[i] |= 8
                advance_reserved(negative)
                assert not words(quiet, negative)
                shots[h] = {}
                for mode in ("tag", "plain"):
                    bank = reserve(quiet, [i])
                    assert not (bank.mask & 8).any()
                    if mode == "tag":
                        bank.mask[i] |= 8
                    advance_reserved(bank, [i])
                    shots[h][mode] = words(quiet, bank)
            result[str(r)] = dict(
                grants=contacts,
                bids=original_bids,
                shots=shots,
                potentialVacancies=sorted(vacancies[r][ARMS.index(arm)]),
            )
        return result

    return SOURCE["MOUNT"](width, continuation=expose, pending_at_20=False)


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record", "--equal"}:
        raise SystemExit("Keep assertions enabled.")
    data = {}
    for width in (14, 18):
        row = data[str(width)] = acquire(width, "--equal" in sys.argv)
        for radius in ("4", "7"):
            books = {
                a: {
                    str(h): b["tag"]
                    for h, b in row["trials"][a]["continuation"][radius][
                        "shots"
                    ].items()
                }
                for a in ARMS
            }
            count, pos = READER["census"](row, books)
            print(
                width,
                radius,
                count,
                len(pos),
                [[v % 1000000 for v in k] for k in pos][:24],
                flush=True,
            )
    payload = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / ("equal.json.gz" if "--equal" in sys.argv else "books.json.gz")
    if "--record" in sys.argv:
        with archive.open("xb") as out:
            out.write(gzip.compress(payload, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == payload
