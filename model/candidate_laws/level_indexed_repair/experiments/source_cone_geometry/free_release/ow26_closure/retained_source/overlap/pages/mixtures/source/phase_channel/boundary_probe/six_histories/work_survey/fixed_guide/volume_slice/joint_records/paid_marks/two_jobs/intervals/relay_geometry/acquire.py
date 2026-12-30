"""Purchase four-direction work surveys on live copies at Z's twentieth receipt."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parent
JOBS = HERE.parents[1]
OLD = run_path(str(JOBS / "run.py"))
RELAY = run_path(str(JOBS.parent / "acquire.py"))
J = RELAY["J"]


def capture(width, reverse=False):
    from continuation import reserve
    from engine import Settlement

    rig = J["MOUNT"](int(width))
    give, loc, homes = rig["give"], rig["loc"], rig["homes"]
    panel = OLD["load"](JOBS / "jobs.json.gz")[width]
    dates = OLD["load"](J["PHASE"] / "dates.json.gz")[width]["tests"]
    src, writers, hubs, z = rig["src"], panel["writers"], panel["hubs"], panel["z"]
    prime = give(Settlement(rig["mesh"]).advance(), hubs)
    landmarks = [z, *panel["roster"][str(z)]["doors"]]
    assert len(set(landmarks)) == 4
    mesh = rig["mesh"]
    def names(route):
        return [homes[i] if 0 <= i < mesh.sink else None for i in route]

    watched = set(landmarks)
    for h in landmarks:
        watched.update(n for n in names(mesh.near[loc(h)]) if n is not None)
    roster = {str(h): {"doors": names(mesh.near[loc(h)]), "incoming": names(mesh.priority[loc(h)])}
              for h in watched}

    def record(before, after):
        start, end = before.credit + before.debit, after.credit + after.debit
        return {str(homes[i]): after.words(i)[int(start[i]):int(end[i])].tobytes().hex()
                for i in np.flatnonzero(end != start)}

    def survey(cut):
        def purchase(v, n):
            end = give(cut, [v] * n)
            assert end.settled and not end.remaining
            words = record(cut, end)
            return {str(h): words.get(str(h), "") for h in watched}
        return {
            "local": {str(h): [int(cut.hand[loc(h)]), int(cut.credit[loc(h)]),
                               int(cut.debit[loc(h)])] for h in watched},
            "empty": purchase(z, 0),
            "columns": {str(n): {str(h): purchase(h, n) for h in landmarks} for n in (24, 96)},
        }

    result = {"landmarks": landmarks, "roster": roster, "cases": {}}
    for key, controls in panel["cases"].items():
        result["cases"][key] = {}
        for mode, archived in controls.items():
            bank = prime
            frames = []
            def stage(funds):
                nonlocal bank
                previous = bank
                bank = give(previous, funds)
                frames.append(record(previous, bank))

            stage([h for h, s in zip(hubs, mode) if s == "E"])
            for bits in key.split("/"):
                stage([h for bit, hub, group in zip(bits, hubs, src["groups"])
                       for h in ([hub] * 3 if bit == "1" else group)])
            stage([h for h, s in zip(hubs, mode) if s == "L"])
            stage([h for h in rig["panel"]["callers"] for _ in range(4)])
            path = rig["panel"]["path"]
            for i in range(len(archived["frames"]) - 6):
                stage([h for h in (path[i],path[-1-i]) for _ in range(4)])
            stage([h for h in dates[key]["ordinary"]["funded"] for _ in range(16)])
            assert frames == archived["frames"] and bank.credit[loc(z)] == 17
            if key == "00/11" and mode == "EE":
                result["before"] = survey(bank)
            book = OLD["J"]["tapes"](frames)
            bits = [OLD["R"]["meter"](book[h], h, u, panel["roster"]) for h, u in zip(writers, hubs)]
            rails = list(zip(writers, hubs, [7, 5]))
            ask = RELAY["REPORT"]["ask"]
            ordinary_pay = ask.__globals__["pay"]
            here = {}
            def observe(stage_bank, payer):
                old_credit = int(stage_bank.credit[loc(z)])
                paid = ordinary_pay(stage_bank, payer)
                if old_credit == 19 and stage_bank.credit[loc(z)] == 20:
                    assert not here and paid and int(paid[1]) == z and paid[-1] == 20
                    here["cut"] = reserve(stage_bank, [])
                    here["ticket"] = paid
                return paid
            with patch.dict(ask.__globals__, {"pay": observe}):
                request = RELAY["forward"](bank, rig, record, bits, rails, False, reverse)
            if reverse:
                assert request["first"] == archived["request"]["first"]
            else:
                assert request == archived["request"]
            cut = here["cut"]
            case = {"ticket": here["ticket"], "at20": record(bank, cut), "survey": survey(cut)}
            if reverse:
                case["request"] = request
            result["cases"][key][mode] = case
    return result


if __name__ == "__main__":
    args = sys.argv[1:]
    if not __debug__ or set(args) - {"--reverse", "--record"} or len(args) != len(set(args)):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    reverse = "--reverse" in args
    data = {w: capture(w, reverse) for w in ("3", "5")}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / ("reverse.json.gz" if reverse else "books.json.gz")
    if "--record" in args:
        with file.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print("All two-writer preparations and their paid Z[20] surveys replayed.")
