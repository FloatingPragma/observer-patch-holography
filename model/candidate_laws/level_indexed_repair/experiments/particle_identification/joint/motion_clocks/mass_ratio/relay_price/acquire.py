"""Fork the unaltered two-emission instrument before its first native debit."""

from hashlib import sha256
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
SCI = HERE.parents[1]
LIB = runpy.run_path(str(SCI / "acquire.py"))
LAB, SPHERE = LIB["LAB"], LIB["SPHERE"]
PLAN = "69dd9dc23c2580a8d919c31d0f6ccfbdaceb4172f2b96e2a8e61d0aed54708db"


def inspect(bank, ids, relay, listener, mount):
    doors = SPHERE.chart(relay)
    witness = doors[(doors.index(listener) + 1) % 3]
    marker = next(
        q for q in SPHERE.chart(witness) if q != relay and not SPHERE.drain(q // 2)
    )
    assert marker != relay and relay not in SPHERE.chart(marker)
    grants = [ids[marker]] * 4 + [ids[relay]]
    cp = SPHERE.reserve(bank, grants)
    SPHERE.advance_reserved(cp, grants[:4], limit=0)
    frames = []

    def attempt(home, n):
        pre = LAB["counts"](cp)
        result = [int(mount(cp, [ids[home]])) for _ in range(n)]
        frames.append(LAB["delta"](cp, pre))
        return result

    early = attempt(relay, 2)
    assert early[0] == 0 and early[1] in (0, 8)
    assert attempt(marker, 3) == [0] * 3
    SPHERE.advance_reserved(cp, [ids[relay]], limit=0)
    assert attempt(relay, 1) == [0]
    return dict(relay=relay, witness=witness, marker=marker, frames=frames)


def run(width, old):
    labs = [(LIB["HL"], LIB["LEFT"]), (LIB["HR"], LIB["RIGHT"])]
    active = {*LIB["RING"], *(LIB[k] for k in ("X", "CLOCK", "K1", "K2", "PARK"))}
    out = []
    for prio, trials in enumerate(old["arms"]):
        bare, ids, roster = LAB["apparatus"](width, prio, False, active)
        entries = []
        addon = {}
        inv = {n: h for h, n in ids.items()}
        for n, row in enumerate(trials):
            scans = []
            mount = LAB["mounted"]

            def hooked(bank, homes):
                if not scans:
                    assert not LAB["counts"](bank).any()
                    for relay, listener in labs:
                        scan = inspect(bank, ids, relay, listener, mount)
                        for block in scan["frames"]:
                            for h in block:
                                i = ids[int(h)]
                                addon[h] = [
                                    [
                                        None if k == bare.a.sink else inv[int(k)]
                                        for k in bare.near[i]
                                    ],
                                    [
                                        None if k < 0 else inv[int(k)]
                                        for k in bare.priority[i]
                                    ],
                                ]
                        scans.append(scan)
                return mount(bank, homes)

            LAB["mounted"] = hooked
            try:
                actual = LIB["take"](
                    bare, ids, roster, row["slow"], row["bits"], row["science"]
                )
            finally:
                LAB["mounted"] = mount
            assert actual == row["data"]
            entries.append({"index": n, "scans": scans})
        out.append({"priority": prio, "roster": addon, "entries": entries})
    return out


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    old = json.loads(gzip.decompress((SCI / "books.json.gz").read_bytes()))
    data = run(5, old)
    assert data == run(9, old)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    f = HERE / "books.json.gz"
    if sys.argv[1:]:
        with f.open("xb") as h:
            h.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(f.read_bytes()) == raw
    print(
        "64 unchanged science/blank executions and 128 pre-emission funded relay assays passed across both collars."
    )
