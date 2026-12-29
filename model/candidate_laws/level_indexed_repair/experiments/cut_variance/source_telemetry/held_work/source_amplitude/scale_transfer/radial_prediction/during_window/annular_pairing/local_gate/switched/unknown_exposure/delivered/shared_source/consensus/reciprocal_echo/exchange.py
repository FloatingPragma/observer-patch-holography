"""Send the two locally timed readings to the other observer on an original held bank."""

from argparse import ArgumentParser
from array import array
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
lab = run_path(str(HERE / "acquire.py"))
rig = lab["rig"]


def local_gaps(raw, path, tip, sites):
    result = {}
    for h in (path[0], tip):

        def readings(code):
            dates = []
            tick = 0
            for w in bytes.fromhex(raw[str(h)]):
                op = w & 7
                tick += int(op >= 3)
                if op == code:
                    dates.append(tick)
            return dates

        i = path.index(h)
        slot = sites[h]["near"].index(path[i + 1])
        frm = path[-2] if i == 0 else path[i - 1]
        rec = 3 + sites[h]["priority"].index(frm)
        dates = readings(rec)
        assert len(dates) == 1
        send = readings(slot)
        if i == 0:
            assert len(send) == 1
            result[h] = dates[0] - send[0]
        else:
            assert len(send) == 2
            result[h] = send[1] - dates[0]
    return result


def tell(base, sites, path, code, maximum, mute):
    # Every sender spends 3*maximum through its native doors including
    # the complementary frame. Fixed local funding marks bracket both.
    budget = {h: 3 * maximum + 2 for h in path}
    bank = rig["radial"]["reserve"](base, budget)
    messages = []
    for i, q in enumerate((code, maximum - code)):
        rig["take"](bank, {h: 3 * maximum + 1 if not i else 1 for h in path}, limit=0)
        mark = rig["point"](bank)
        for j, h in enumerate(path[:-1]):
            if j:
                op = 3 + sites[h]["priority"].index(path[j - 1])
                q = sum((int(w) & 7) == op for w in bank.words(h)[mark[h] :])
            if mute and h == 64:
                q = maximum if i else 0
            rig["pay"](bank, array("i", [h]) * (3 * q))
        messages.append(rig["since"](bank, mark))
    return bank, messages


def run():
    arm, mask, base, _, _, _, _, sites = next(
        row
        for row in lab["prefix"]["prepared_frames"]()
        if row[0] == "annulus" and row[1] == 0
    )
    archived = json.loads(gzip.decompress((HERE / "crossed.json.gz").read_bytes()))
    out = {}
    for mode in ("held", "late"):
        bank = base
        data = {}
        for rev in (False, True):
            path, tip, helper = lab["route"](sites, 91, rev)
            bank, raw = lab["window"](bank, sites, path, tip, helper, mode, 8)
            assert raw == archived["annulus/0"]["91"][mode][int(rev)]
            data.update(
                {
                    (h, "wait" if h == tip else "echo"): v
                    for h, v in local_gaps(raw, path, tip, sites).items()
                }
            )
        for mute in (False, True):
            later = bank
            rows = []
            for x, y in ((43, 91), (91, 43)):
                path = lab["route"](sites, 91, x == 91)[0]
                path = path[: path.index(y) + 1]
                assert 64 in path[1:-1]
                for name, maximum in (("echo", 3), ("wait", 10)):
                    code = data[x, name] + int(name == "wait")
                    assert 0 < code < maximum
                    later, frames = tell(later, sites, path, code, maximum, mute)
                    rows.append(frames)
            out[f"{mode}/{int(mute)}"] = rows
    return out


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    payload = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "exchange.json.gz"
    if args.record:
        dest.write_bytes(gzip.compress(payload, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == payload
    print(
        "Both observers exchanged their local gap and wait, with matched muted controls."
    )
