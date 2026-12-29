"""Compare a paid local turn before or after a marked window at the independent catchers."""

from argparse import ArgumentParser
from array import array
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
prefix = run_path(str(HERE.parents[1] / "prefixes.py"))
reader = run_path(str(HERE / "read.py"))
rig = prefix["rig"]


def frame(base, source, targets, early):
    budget = {h: 3 for h in source | set(targets)}
    bank = rig["radial"]["reserve"](base, budget)
    rig["take"](bank, {h: 3 for h in source}, limit=0)
    rig["take"](bank, {h: 1 for h in targets}, limit=0)
    opening = rig["point"](bank)
    credit = {h: int(bank.credit[h]) for h in targets}
    sends = {h: list(map(int, bank.sent[h])) for h in source}

    def release():
        for h in sorted(source):
            rig["pay"](bank, array("i", [h]) * 3)

    if early:
        release()
    closing = rig["point"](bank)
    at_close = {h: int(bank.credit[h]) for h in targets}
    rig["take"](bank, {h: 2 for h in targets}, limit=0)
    if not early:
        release()
    record = rig["since"](bank, opening)
    for h in source:
        assert list(map(int, bank.sent[h])) == [v + 1 for v in sends[h]]
    marked = {}
    for h in targets:
        i, j = int(opening[h]), int(closing[h])
        if i == j:
            assert bank.funding_log[h, i][-2:] == (1, 2)
        else:
            assert bank.funding_log[h, i][-1] == 1 and bank.funding_log[h, j][-1] == 2
        marked[h] = [i, j, credit[h], at_close[h], int(bank.credit[h])]
    return dict(words=record, marked=marked, sourceOrdinals=sends)


def run():
    gates, aperture = reader["aperture"]()
    _, _, targets = reader["calibration_design"](gates, aperture)
    region = next(c[2][8][0] for c in rig["cases"]() if c[0] == "1500/0/baseline")
    results = {}
    for arm, mask, bank, _, report, rim, _, sites in prefix["prepared_frames"]():
        assert list(rim) == list(gates)
        source = {min(set(sites[h]["near"]) & region) for h in targets}
        expected = {h: len(set(sites[h]["near"]) & source) for h in targets}
        assert all(n > 0 for n in expected.values())
        early = frame(bank, source, targets, True)
        late = frame(bank, source, targets, False)
        assert (
            late["words"] == early["words"]
            and late["sourceOrdinals"] == early["sourceOrdinals"]
        )
        for h, v in expected.items():
            _, _, a, b, c = early["marked"][h]
            assert c - b == 0 and b - a == v
            _, _, d, e, f = late["marked"][h]
            assert f - e == v and d == e == a and f == c
        results[f"{arm}/{mask}"] = dict(
            reportCredits=report["receiverCredits"],
            words=early["words"],
            sourceOrdinals=early["sourceOrdinals"],
            early=early["marked"],
            late=late["marked"],
        )
    assert len(results) == 32
    return results


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "standard-books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Verified 64 paid standard and delayed-control frames on the original source preparations."
    )
