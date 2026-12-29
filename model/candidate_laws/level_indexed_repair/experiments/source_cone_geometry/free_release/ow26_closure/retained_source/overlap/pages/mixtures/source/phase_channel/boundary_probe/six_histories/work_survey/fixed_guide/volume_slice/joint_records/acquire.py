"""Mark the admission boundary on copies of four established date-11 preparations."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
GUIDE = HERE.parents[1]
SIX = GUIDE.parents[1]
PHASE = SIX.parents[1]
PREP = run_path(str(PHASE / "acquire.py"))
MOUNT = run_path(str(PREP["ADAPTIVE"]))["mount"]
REPORT = run_path(str(HERE / "report.py"))
KEYS = ("00/11", "01/10", "10/01", "11/00")


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def capture(width):
    from engine import Settlement
    from continuation import reserve

    rig = MOUNT(int(width))
    mesh, loc, homes, give = (rig[k] for k in ("mesh", "loc", "homes", "give"))
    panel, facts = rig["panel"], rig["src"]
    hubs, groups = facts["hubs"], facts["groups"]
    old = load(PHASE / "books.json.gz")[width]["shots"]
    dated = load(PHASE / "dates.json.gz")[width]["tests"]
    reference = load(GUIDE / "books.json.gz")[width]
    z = reference["landmarks"][-1]
    pair = [7, 5]
    assert all(h in g for h, g in zip(pair, groups, strict=True))
    roster = {}

    def words(a, b):
        lo, hi = a.credit + a.debit, b.credit + b.debit
        result = {}
        for site in np.flatnonzero(lo != hi):
            h = str(homes[site])

            def public(j):
                return homes[j] if 0 <= j < mesh.sink else None

            roster[h] = dict(
                doors=[public(j) for j in mesh.near[site]],
                incoming=[public(j) for j in mesh.priority[site]],
            )
            result[h] = b.words(site)[int(lo[site]) : int(hi[site])].tobytes().hex()
        return result

    def plain(t):
        return {
            h: bytes(x % 8 for x in bytes.fromhex(row)).hex()
            for h, row in t.items()
            if row
        }

    opening = give(Settlement(mesh).advance(), hubs)
    cases = {}
    broken = {}
    for key in KEYS:
        s, x = key.split("/")
        record = old[key]
        case = {}
        labels = ["never", "early", "between", "late"]
        if key == "00/11":
            labels.append("extra")
        for label in labels:
            bank = reserve(opening, [])
            stages = []

            def stage(sites):
                nonlocal bank
                last = bank
                bank = give(bank, sites)
                stages.append(words(last, bank))

            def mark():
                for h, marker in zip(hubs, (1, 4), strict=True):
                    assert not bank.mask[loc(h)] & marker
                    bank.mask[loc(h)] |= marker

            if label == "extra":
                for h in hubs:
                    bank.mask[loc(h)] |= 16
            for setting, at in ((s, "early"), (x, "between")):
                if label == at:
                    mark()
                stage(
                    [
                        h
                        for bit, donor, three in zip(setting, hubs, groups, strict=True)
                        for h in ([donor] * 3 if bit == "1" else three)
                    ]
                )
            if label == "late":
                mark()
            stage(hubs)
            stage([h for h in panel["callers"] for j in range(4)])
            for n in range(len(record["frames"]) - 3):
                stage(
                    [
                        h
                        for h in (panel["path"][n], panel["path"][-1 - n])
                        for j in range(4)
                    ]
                )
            original = [facts["cases"][s]["pre"], *record["frames"]]
            assert list(map(plain, original)) == list(map(plain, stages))
            if label == "never":
                assert original == stages
            meters = dated[key]["ordinary"]["meters"]
            if label == "extra":
                readings = []
                for i, (holder, writer, _) in enumerate(meters):
                    value = int(bank.page[loc(holder), (0, 7)[i // 3]])
                    stamp, author = divmod(value, 1 << 32)
                    readings.append(
                        [holder, homes[author - 1] if author else None, stamp]
                    )
                assert readings[0][1] is None
                broken = dict(stages=stages, meters=readings)
                continue
            funded = []
            actual = []
            for n, (h, writer, _) in enumerate(meters):
                side, role = divmod(n, 3)
                date, author = divmod(int(bank.page[loc(h), (0, 7)[side]]), 1 << 32)
                assert author and homes[author - 1] == writer and date == 3, (
                    width,
                    key,
                    label,
                    n,
                    h,
                    date,
                    writer,
                    homes[author - 1],
                )
                if role == date - 2:
                    funded.append(h)
                actual.append([h, writer, date])
            assert actual == meters and funded == dated[key]["ordinary"]["funded"]
            stage([h for h in funded for j in range(16)])
            assert plain(stages[-1]) == plain(dated[key]["ordinary"]["words"])
            decisions = []
            for witness, hub, marker in zip(pair, hubs, (1, 4), strict=True):
                h = str(witness)
                incoming = (
                    rig["mesh"].priority[loc(witness)].tolist().index(loc(hub)) + 3
                )
                tape = bytes.fromhex("".join(t.get(h, "") for t in stages))
                assert tape and tape[0] % 8 == incoming
                decisions.append(int((tape[0] >> 3) & marker == 0))
            path, sentinel = REPORT["enrolled"](homes)
            assert path[3] == z
            requests = {"normal": REPORT["ask"](bank, rig, words, decisions)}
            if label == "between":
                requests.update(
                    reverse=REPORT["ask"](bank, rig, words, decisions, True),
                    flip=REPORT["ask"](
                        bank, rig, words, [1 - decisions[0], decisions[1]]
                    ),
                )
            assays = {}
            watched = reference["cases"][key]["settings"]["late"]["book"]["local"]
            for mode in ("late", "left", "right"):
                guide = reference["cases"][key]["settings"][mode]
                cut = give(bank, guide["early"])
                lanes = {}
                for buyer in reference["landmarks"]:
                    surveyed = give(cut, [buyer] * 96)
                    measured = words(cut, surveyed)
                    sample = {h: measured.get(h, "") for h in watched}
                    assert plain(sample) == plain(
                        guide["book"]["columns"]["96"][str(buyer)]
                    )
                    lanes[str(buyer)] = sample
                    done = give(surveyed, guide["late"])
                    assert done.settled
                assays[mode] = lanes
            case[label] = dict(
                layers=stages[:2],
                report=stages[-1],
                through=stages[2:-1],
                meters=actual,
                assays=assays,
                requests=requests,
                z_start=int(bank.credit[loc(z)]),
            )
        cases[key] = case
    return dict(
        roster=roster,
        hubs=hubs,
        witness=pair,
        z=z,
        path=path,
        ack=sentinel,
        cases=cases,
        extra_marker=broken,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = {w: capture(w) for w in ("3", "5")}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:]:
        with dest.open("xb") as out:
            out.write(gzip.compress(raw, compresslevel=9, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("Replayed 32 signal preparations, 480 independently paid survey columns.")
