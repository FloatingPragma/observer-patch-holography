"""Survey the registered source boundary at the cut of the remote paired receipt."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PAGES = HERE.parents[2]
LAB = run_path(str(PAGES / "acquire.py"))


def capture(width, panel, src, aperture):
    from continuation import advance_reserved, reserve
    from engine import Settlement, totals

    mesh, loc, _ = LAB["RIG"]["opening"](0, 1, width)
    labels = [2 * home + lane for home in mesh.names for lane in (0, 1)]
    new_mask = mesh.mask.copy()
    for h, mask in panel["settings"]["both"]["marks"].items():
        new_mask[loc(int(h))] = mask
    mesh = replace(mesh, mask=new_mask)
    roster = {}

    def give(bank, grants):
        addresses = [loc(h) for h in grants]
        child = reserve(bank, addresses)
        if getattr(bank, "cut_vacancies", False):
            # The lab removed six units after their histories were recorded.
            # Size just the new journal extension with the independent legal queue.
            stock = bank.stock.copy()
            np.add.at(stock, addresses, 1)
            final, turns, sent = totals(
                replace(bank.a, stock=stock, hand=bank.hand.copy())
            )
            child.expected = final, turns, bank.sent + sent
            received = np.zeros_like(bank.credit)
            np.add.at(received, bank.near.ravel(), sent.ravel())
            received[mesh.sink] = 0
            prefix = bank.debit + bank.credit
            sizes = prefix + sent.sum(axis=1) + received
            child.start = np.r_[np.int64(0), np.cumsum(sizes)]
            child.tape = np.zeros(int(child.start[-1]), dtype=np.uint8)
            assert child.front.shape[1] >= max(
                int(bank.credit[h] + received[h]) for h in (0, mesh.bea)
            )
            for k in np.flatnonzero(prefix):
                start = child.start[k]
                child.tape[start : start + prefix[k]] = bank.words(k)
            child.cut_vacancies = True
        advance_reserved(child, addresses)
        assert child.settled
        return child

    def words(before, after):
        previous = before.credit + before.debit
        present = after.credit + after.debit
        records = {}
        for k in np.flatnonzero(previous != present):
            h = labels[k]

            def label(j):
                return labels[j] if 0 <= j < mesh.sink else None

            roster[str(h)] = {
                "doors": [label(j) for j in mesh.near[k]],
                "incoming": [label(j) for j in mesh.priority[k]],
            }
            records[str(h)] = after.words(k)[int(previous[k]) :].tobytes().hex()
        return records

    primed = give(Settlement(mesh).advance(), src["hubs"])
    path = panel["path"]
    w = path[len(path) // 2]
    payers = sorted({v for _, v in aperture["gates"]})
    results = {}
    for arm in ("00", "01", "10", "11", "0-", "-0", "--", "vacant", "restored"):
        source_grants = []
        bits = "00" if arm in ("vacant", "restored") else arm
        for choice, group, hub in zip(bits, src["groups"], src["hubs"], strict=True):
            if choice == "0":
                source_grants.extend(group)
            elif choice == "1":
                source_grants.extend([hub] * 3)
        bank = give(primed, source_grants)
        bank = give(bank, src["hubs"])
        bank = give(bank, [h for h in panel["callers"] for _ in range(4)])
        for i in range(9):
            bank = give(bank, [h for h in (path[i], path[-1 - i]) for _ in range(4)])
        if arm in ("vacant", "restored"):
            full = bank
            bank = reserve(full, [])
            sites = sum(src["groups"], [])
            for home in sites:
                site = loc(home)
                assert bank.stock[site] == 1
                bank.stock[site] -= 1
                bank.stock[mesh.sink] += 1
            bank.cut_vacancies = True
            if arm == "restored":
                bank = give(bank, sites)
                assert np.array_equal(bank.stock[: mesh.sink], full.stock[: mesh.sink])
            for field in ("credit", "debit", "hand", "mask", "page"):
                assert np.array_equal(getattr(bank, field), getattr(full, field))
        pages = []
        for j in (0, 7):
            val = int(bank.page[loc(w), j])
            stamp, author = divmod(val, 1 << 32)
            pages.append([labels[author - 1], stamp] if author else None)
        # Directly witness the grants required for a fresh paid task at each of six stores.
        jobs = {}
        failed_jobs = {}
        for sites in src["groups"]:
            for h in sites:
                for n in (1, 2):
                    child = give(bank, [h] * n)
                    if child.debit[loc(h)] > bank.debit[loc(h)]:
                        jobs[str(h)] = [n, words(bank, child)]
                        break
                    assert n == 1
                    failed_jobs[str(h)] = words(bank, child)
                assert str(h) in jobs
        rays = {}
        for v in payers:
            flights = []
            before = bank
            for _ in range(6):
                after = give(before, [v])
                flights.append(words(before, after))
                before = after
            rays[str(v)] = flights
        results[arm] = {
            "receipt": int(bank.credit[loc(w)]),
            "pages": pages,
            "jobs": jobs,
            "failed_one_grant_jobs": failed_jobs,
            "rays": rays,
        }
    return {"roster": roster, "arms": results}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    panel = LAB["read"](PAGES / "books.json.gz")
    src = LAB["read"](PAGES.parent / "books.json.gz")["2"]
    region = LAB["read"](PAGES.parent / "aperture/books.json.gz")["2"]
    data = {w: capture(int(w), p, src, region) for w, p in panel.items()}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:]:
        with dest.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(
        "Both aperture surveys, original page histories, blanks and storage jobs reproduced."
    )
