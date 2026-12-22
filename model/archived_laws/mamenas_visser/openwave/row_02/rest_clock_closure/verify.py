"""Verify both archived experiments, numerical conclusions and input pins without NumPy."""

import gzip
import hashlib
import json
import runpy
from pathlib import Path

HERE = Path(__file__).resolve().parent


def run():
    summaries = []
    for code, saved in (
        ("headline.py", "results.json"),
        ("bare_headline.py", "bare-results.json"),
    ):
        rebuilt = runpy.run_path(str(HERE / code))["decode"]()
        normalized = json.loads(json.dumps(rebuilt))
        if normalized != json.loads((HERE / saved).read_text()):
            raise ValueError(f"independent reading of {saved} differs")
        summaries.append(rebuilt)
    compensated, bare = summaries
    fixed, driven = [
        json.loads(gzip.decompress((HERE / name).read_bytes()))
        for name in ("counts.json.gz", "bare-counts.json.gz")
    ]
    for field in (
        "sphere_excerpt_sha256",
        "optical_calibration_sha256",
        "shots_per_table",
    ):
        assert fixed[field] == driven[field]
    assert [x["seed"] for x in fixed["labs"]] == [862301, 862303]
    assert [x["seed"] for x in driven["labs"]] == [862307, 862311]
    for first, second in zip(compensated["labs"], bare["labs"], strict=True):
        assert first["station"] == second["station"]
        for a, b in zip(first["sources"], second["sources"], strict=True):
            assert a["port"] == b["port"] == a["matching_standard"]
            assert b["joint_lower_requirement"] > b["joint_upper_requirement"]
            assert b["common_passive_gap_exists_within_outer_bounds"] is False
    starts = compensated["original_starts"] + bare["original_starts"]
    assert starts == 6543114240
    pins = (HERE / "SOURCE.sha256").read_text().splitlines()
    repo = HERE.parents[5]
    for line in pins:
        expected, path = line.split("  ", 1)
        if hashlib.sha256((repo / path).read_bytes()).hexdigest() != expected:
            raise ValueError(f"changed input {path}")
    receipt = json.loads((HERE / "RECEIPT.json").read_text())
    assert (
        receipt["preparation"]["full_source_sha256"] == fixed["sphere_excerpt_sha256"]
    )
    assert (
        receipt["standard"]["calibration_file_digest"]
        == fixed["optical_calibration_sha256"]
    )
    for acquisition, summary in zip(receipt["acquisitions"], summaries, strict=True):
        assert acquisition["simulated_original_starts"] == summary["original_starts"]
        assert (
            acquisition["uncompressed_sha256"] == summary["ledger_uncompressed_sha256"]
        )
    for line in (HERE / "MANIFEST.sha256").read_text().splitlines():
        expected, filename = line.split("  ", 1)
        if hashlib.sha256((HERE / filename).read_bytes()).hexdigest() != expected:
            raise ValueError(f"changed study file {filename}")
    return starts, len(pins)


if __name__ == "__main__":
    starts, pins = run()
    print(
        f"{starts:,} simulated original starts; 8/8 station/source matches; "
        f"8/8 inconsistent passive gaps; {pins} source pins verified."
    )
