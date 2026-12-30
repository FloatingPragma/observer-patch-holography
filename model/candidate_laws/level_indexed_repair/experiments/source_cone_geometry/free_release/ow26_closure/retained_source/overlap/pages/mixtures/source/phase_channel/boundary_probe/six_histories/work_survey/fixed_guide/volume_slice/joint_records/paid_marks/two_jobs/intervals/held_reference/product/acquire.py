"""Feed the held driver into direct, crossed and independently ordered writer preparations."""

import gzip
import json
from itertools import pairwise, product
from pathlib import Path
from runpy import run_path
import sys
from unittest.mock import patch
import numpy as np

HERE = Path(__file__).resolve().parent
PREP = run_path(str(HERE.parent / "acquire.py"))
GEO = run_path(str(HERE.parents[1] / "relay_geometry/acquire.py"))
GET = PREP["load"]


def capture():
    from continuation import reserve
    from engine import Settlement

    windows, driver_roster, w, peer = PREP["extend"]()
    driver = windows["ordinary 97-120"]
    signed = GET(HERE.parent / "books.json.gz")
    assert all(
        driver[k] == signed["windows"]["ordinary 97-120"][k]
        for k in ("start", "end", "driver")
    )
    rig = GEO["J"]["MOUNT"](5)
    give, loc, homes = rig["give"], rig["loc"], rig["homes"]
    panel = GET(PREP["JOBS"] / "jobs.json.gz")["5"]
    geometry = GET(HERE.parents[1] / "relay_geometry/books.json.gz")["5"]
    z = panel["z"]
    writers = panel["writers"]
    hubs = panel["hubs"]
    primed = give(Settlement(rig["mesh"]).advance(), hubs)
    dates = GET(PREP["RELAY"]["DATES"])["5"]["tests"]

    def record(a, b):
        lo = a.credit + a.debit
        hi = b.credit + b.debit
        return {
            str(homes[i]): b.words(i)[int(lo[i]) : int(hi[i])].tobytes().hex()
            for i in np.flatnonzero(lo != hi)
        }

    def measure(words, mode):
        bank = primed
        frames = []
        key = "/".join(words)

        def stage(orders):
            nonlocal bank
            prev = bank
            bank = give(prev, orders)
            assert bank.settled
            frames.append(record(prev, bank))

        stage(hubs if mode == "EE" else [])
        for word in words:
            stage(
                [
                    v
                    for bit, h, group in zip(
                        word, hubs, rig["src"]["groups"], strict=True
                    )
                    for v in ([h] * 3 if bit == "1" else group)
                ]
            )
        stage(hubs if mode == "LL" else [])
        stage([h for h in rig["panel"]["callers"] for _ in range(4)])
        route = rig["panel"]["path"]
        for i in range(len(route) // 2):
            stage([h for h in (route[i], route[-1 - i]) for _ in range(4)])
            if all(bank.page[loc(w), slot] for slot in (0, 7)):
                break
        selected = []
        for i, (holder, writer, stamp) in enumerate(dates[key]["ordinary"]["meters"]):
            item, who = divmod(int(bank.page[loc(holder), (0, 7)[i // 3]]), 1 << 32)
            assert who and homes[who - 1] == writer and item == stamp == 3
            if i % 3 == item - 2:
                selected.append(holder)
        stage([v for v in selected for _ in range(16)])
        assert bank.credit[loc(z)] == 17
        tape = PREP["OLD"]["J"]["tapes"](frames)
        bits = [
            PREP["OLD"]["R"]["meter"](tape[v], v, u, panel["roster"])
            for v, u in zip(writers, hubs, strict=True)
        ]
        rails = list(zip(writers, hubs, (7, 5), strict=True))
        ask = GEO["RELAY"]["REPORT"]["ask"]
        pay = ask.__globals__["pay"]
        stop = {}

        def watch(part, payer):
            old = int(part.credit[loc(z)])
            ticket = pay(part, payer)
            if old == 19 and part.credit[loc(z)] == 20:
                assert not stop and ticket and int(ticket[1]) == z
                stop.update(cut=reserve(part, []), ticket=ticket)
            return ticket

        with patch.dict(ask.__globals__, {"pay": watch}):
            request = GEO["RELAY"]["forward"](
                bank, rig, record, bits, rails, False, False
            )
        cut = stop["cut"]
        ref = geometry["cases"][key][mode]
        watched = ref["survey"]["local"]

        def purchase(v, n):
            end = give(cut, [v] * n)
            assert end.settled and not end.remaining
            words = record(cut, end)
            return {h: words.get(h, "") for h in watched}

        survey = {
            "local": {
                h: [
                    int(cut.hand[loc(int(h))]),
                    int(cut.credit[loc(int(h))]),
                    int(cut.debit[loc(int(h))]),
                ]
                for h in watched
            },
            "empty": purchase(z, 0),
            "columns": {"96": {str(v): purchase(v, 96) for v in geometry["landmarks"]}},
        }
        report = {"frames": frames, "request": request}
        assert report == signed["specimens"][key + " " + mode]
        assert survey == {
            **ref["survey"],
            "columns": {"96": ref["survey"]["columns"]["96"]},
        }
        assert stop["ticket"] == ref["ticket"] and record(bank, cut) == ref["at20"]
        return {
            "report": report,
            "ticket": stop["ticket"],
            "prefix": record(bank, cut),
            "survey": survey,
        }

    seq, end = PREP["DRIVER"]["READ"]["settings"](
        driver["driver"], w, peer, driver_roster, driver["start"]
    )
    assert list(end) == driver["end"]
    paths = {}
    specimens = {}
    settings = {
        "direct": ((0, 0), (1, 1)),
        "crossed": ((0, 1), (1, 0)),
        "product": tuple(product(range(2), repeat=2)),
    }
    for i, (a, b) in enumerate(pairwise(seq)):
        if a[0] == b[0] or a[1] == b[1]:
            continue
        toggles = (a, b)
        row = {}
        for control, selectors in settings.items():
            submissions = []
            for left, right in selectors:
                initial = toggles[left][0] + toggles[right][1]
                final = toggles[1 - left][0] + toggles[1 - right][1]
                for mode in ("EE", "LL"):
                    item = measure((initial, final), mode)
                    name = initial + "/" + final + " " + mode
                    assert item == specimens.setdefault(name, item)
                    submissions.append(name)
            row[control] = submissions
        paths[str(i)] = row
    return {"driver": driver, "paths": paths, "specimens": specimens}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing file.")
    raw = json.dumps(capture(), sort_keys=True, separators=(",", ":")).encode()
    p = HERE / "books.json.gz"
    if sys.argv[1:]:
        with p.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(p.read_bytes()) == raw
    print(
        "Direct, crossed and independent writer orders reproduced through Z's priced sixth echo."
    )
