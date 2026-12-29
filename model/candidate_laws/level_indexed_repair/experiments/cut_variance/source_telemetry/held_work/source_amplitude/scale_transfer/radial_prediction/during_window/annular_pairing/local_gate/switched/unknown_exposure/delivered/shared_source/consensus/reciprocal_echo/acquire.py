"""Send and return a locally triggered challenge on both source timing arms."""

from argparse import ArgumentParser
from array import array
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
prefix = run_path(str(HERE.parent / "prefixes.py"))
route = run_path(str(HERE / "paths.py"))["route"]
rig = prefix["rig"]


def window(source, sites, path, tip, helper, mode, wait=2):
    fuel = {h: 3 for h in path}
    fuel[tip] = 6
    fuel[helper] = 3 * wait
    bank = rig["radial"]["reserve"](source, fuel)
    rig["take"](bank, fuel, limit=0)
    starts = rig["point"](bank)
    for h, n in fuel.items():
        assert bank.funding_log[h, int(starts[h])][-1] == n

    def hears(h, peer):
        slot = 3 + sites[h]["priority"].index(peer)
        return sum((int(w) & 7) == slot for w in bank.words(h)[starts[h] :])

    def spend(h, n):
        rig["pay"](bank, array("i", [h]) * n)

    def hold():
        assert hears(helper, tip) >= 1
        spend(helper, 3 * wait)

    announced = mode in ("held", "late")
    if mode != "dark":
        for j, (h, v) in enumerate(zip(path[:-1], path[1:], strict=True)):
            if j:
                prev = path[j - 1]
                assert hears(h, prev) == (2 if prev == tip and announced else 1)
            if h == tip:
                if mode == "muted":
                    break
                if announced:
                    spend(h, 3)
                    if mode == "held":
                        hold()
                        assert hears(tip, helper) == wait
            # On this mounting an eligible sender stops on its first issue
            # through the desired ordinary door, paying the intervening ones.
            for _ in range(3):
                spend(h, 1)
                word = int(bank.words(h)[-1]) & 7
                assert word < 3
                if sites[h]["near"][word] == v:
                    break
            else:
                raise AssertionError("Unserved door")
    if mode == "late":
        assert hears(path[0], path[-2]) == 1
        hold()
    return bank, rig["since"](bank, starts)


def sample():
    rows = {}
    for arm, mask, bank, _, report, _, _, sites in prefix["prepared_frames"]():
        result = {}
        for y in (4, 91, 207):
            for reverse in (False, True):
                path, tip, helper = route(sites, y, reverse)
                modes = ["bare", "held", "late"]
                if mask == 0:
                    modes += ["muted", "dark"]
                result[f"{y}/{int(reverse)}"] = {
                    mode: window(bank, sites, path, tip, helper, mode)[1]
                    for mode in modes
                }
        rows[f"{arm}/{mask}"] = result
    assert len(rows) == 32
    return rows


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    data = json.dumps(sample(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print(
        "Verified 32 source preparations, 576 challenge returns and 24 interrupted controls."
    )
