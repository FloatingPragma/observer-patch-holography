"""Repeat the two source assays, then run fresh native aperture surveys at their common cut."""

import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAW = next(p for p in HERE.parents if p.name == "level_indexed_repair")
prefix = run_path(str(HERE.parent / "prefixes.py"))
rig, radial, native = prefix["rig"], prefix["radial"], prefix["native"]
move = run_path(
    str(
        LAW
        / "experiments/transverse_survey/reciprocal_beams/boundary_range/six_receivers/acquire_modes.py"
    )
)["move"]
ANCHORS = (91, 207, 229, 187, 231)
DOSE = 48


def acquire():
    rows = {}
    sample = next(row for row in rig["cases"]() if row[0].startswith("1500/"))
    region, edges = sample[2][8]
    for arm, mask, bank, _, report, gates, _, sites in prefix["prepared_frames"]():
        key = f"1500/{mask}/{arm}"
        assert set(gates) == {v for _, v in edges}
        assert len(gates) == 40 and len(region) == 145 and 4 in region and 43 in region
        stops = rig["point"](bank)
        phones = set(gates) | set(region)
        for caller in ANCHORS:
            phones.update(sites[caller]["near"])
        row = dict(
            startCredits={str(h): int(bank.credit[h]) for h in phones},
            startVersions={str(h): int(stops[h]) for h in phones},
            startOrdinals={str(h): list(map(int, bank.sent[h])) for h in phones},
            reportCredits=report["receiverCredits"],
            calls={},
        )
        for caller in (*ANCHORS, 4, 43):
            if caller not in region:
                assert sum(v in region for v in sites[caller]["near"]) == 1
            for shutter in [None, 62] if caller == 91 else [None]:
                per_packet = 1 if caller in region else 3
                size = per_packet * DOSE
                trial = radial["reserve"](bank, {caller: 2 * size})
                marks = []
                for _ in range(2):
                    start = rig["point"](trial)
                    rig["take"](trial, {caller: size}, limit=0)
                    assert trial.funding_log[caller, int(start[caller])][-1] == size
                    move(trial, {caller: size}, stop=shutter, ring=region)
                    marks.append(rig["since"](trial, start))
                row["calls"][f"{caller}/{shutter if shutter else 'open'}"] = marks
        rows[key] = row
    assert len(rows) == 32
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    opts = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    result = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if opts.record:
        path.write_bytes(gzip.compress(result, mtime=0))
    assert gzip.decompress(path.read_bytes()) == result
    print("32 original source reports and 512 fresh survey windows verified.")
