"""Measure local credit reports with and without a second grant at 33."""

from gzip import GzipFile, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PAIRS = ((170, 75), (170, 131), (106, 131))


def orders(start):
    plan = run_path(str(HERE / "ten.py"))["menu"](10)["168/27-50-71"]
    residents = sorted(int(u) for u, z in start.items() if z[2] == 1)
    assert len(residents) == 162
    return {
        "base": plan,
        **{str(x): plan + ((None, x, 1),) for x in residents if x not in (131, 170)},
    }


def acquire(paired):
    s = run_path(str(HERE.parents[1] / "acquire.py"))
    n = s["NATIVE"]
    arm = s["SOURCE"]["A"]
    source = n["SOURCE"][arm]
    grants = orders(source["start"])
    if paired:
        grants = {k: plan + ((None, 33, 1),) for k, plan in grants.items()}
    for k in grants:
        if k != "base":
            source["collar"]["grants"].setdefault(k, 0)
    rows = {}
    for u, v in (
        ((170, 75), (170, 73), (106, 131), (170, 139))
        if paired
        else PAIRS + ((170, 73), (106, 215), (170, 139))
    ):
        for reverse in (False, True):
            batch = n["record"](
                reverse, False, readers=(u, v), transfers=grants, arms=(arm,)
            )[arm]
            assert batch.keys() == grants.keys()
            for key, entry in batch.items():
                marks = entry.pop("front")
                before, regs = rows.setdefault(key, [entry, {}])
                assert before == entry
                assert regs.setdefault(f"{u}-{v}", marks) == marks
            print(u, v, reverse, len(rows), flush=True)
    archive(
        "two139" if paired else "one139",
        {k: r[1].pop("170-139") for k, r in rows.items()},
    )
    if not paired:
        archive("forward", {k: r[1].pop("106-215") for k, r in rows.items()})
        marks = {k: r[1].pop("170-73") for k, r in rows.items()}
        archive("seventy_three", marks)
    archive("double" if paired else "extra", rows)


def archive(name, rows):
    data = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / (name + ".json.gz")
    if sys.argv[1:] and not path.exists():
        with (
            path.open("xb") as f,
            GzipFile(filename="", fileobj=f, mode="wb", mtime=0) as z,
        ):
            z.write(data)
    assert decompress(path.read_bytes()) == data
    print(sha256(data).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only a missing archive.")
    acquire(False)
    acquire(True)
