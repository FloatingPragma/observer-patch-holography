"""The lane table is complete, packs without loss, and names existing paths."""
from __future__ import annotations

import re
from fnmatch import fnmatch
import shlex
import sys
from collections import Counter
from pathlib import Path

import yaml

from tools import ci_lanes

ROOT = Path(__file__).resolve().parents[1]


def _job(workflow: str, job: str) -> dict:
    data = yaml.safe_load((ROOT / ".github/workflows" / workflow).read_text(encoding="utf-8"))
    return data["jobs"][job]


def _runs(job: dict) -> str:
    return "\n".join(step.get("run", "") for step in job["steps"])


def test_lane_names_are_unique_and_classified():
    names = Counter(lane.name for lane in ci_lanes.LANES)
    assert not [name for name, count in names.items() if count > 1]
    for lane in ci_lanes.LANES:
        assert lane.profile in {"root", "model"}
        assert lane.commands and lane.minutes > 0


def test_nightly_runs_every_lane_once():
    for job_name, key, profile in (("certificates", "shard", "root"), ("model-lanes", "bucket", "model")):
        job = _job("nightly.yml", job_name)
        buckets = job["strategy"]["matrix"][key]
        assert buckets == list(range(len(buckets))) and job["strategy"]["fail-fast"] is False
        command = f"ci_lanes.py run --profile {profile} --buckets {len(buckets)} --bucket ${{{{ matrix.{key} }}}}"
        assert command in _runs(job)
        packed = ci_lanes.pack(ci_lanes.select(profile), len(buckets))
        assert sorted(lane.name for group in packed for lane in group) == sorted(
            lane.name for lane in ci_lanes.select(profile))
        assert all(packed)
    mandatory = "run_mandatory_suite.py --shard-index ${{ matrix.shard }} --shard-count 6"
    assert mandatory in _runs(_job("nightly.yml", "certificates"))
    assert {"certificates", "model-lanes"} <= set(_job("nightly.yml", "report")["needs"])


def _selected(paths):
    """Test files that pytest collects from one matrix part, as the runner's shell expands it."""
    roots, ignored, patterns = [], [], []
    for token in shlex.split(paths):
        if token.startswith("--ignore="):
            ignored.append(ROOT / token.removeprefix("--ignore="))
        elif token.startswith("--ignore-glob="):
            patterns.append(token.removeprefix("--ignore-glob="))
        else:
            roots += sorted(ROOT.glob(token))
    selected = set()
    for root in roots:
        for path in root.rglob("test_*.py"):
            if any(path.is_relative_to(i) for i in ignored):
                continue
            if any(fnmatch(str(p), g) for g in patterns for p in (path, *path.parents)):
                continue
            selected.add(path)
    return selected


def test_push_model_tests_cover_the_model_tree_once():
    job = _job("ci.yml", "model")
    parts = [_selected(item["paths"]) for item in job["strategy"]["matrix"]["include"]]
    assert all(parts)
    assert set().union(*parts) == set((ROOT / "model").rglob("test_*.py"))
    assert sum(map(len, parts)) == len(set().union(*parts))
    assert "pytest -q -W error -o consider_namespace_packages=true ${{ matrix.paths }}" in _runs(job)


def test_reciprocal_seam_jobs_fetch_the_pinned_collider():
    job = _job("ci.yml", "model")
    for item in job["strategy"]["matrix"]["include"]:
        root = shlex.split(item["paths"])[0]
        assert item.get("collider", False) == root.startswith("model/candidate_laws/reciprocal_seam")
    step, = [step for step in job["steps"] if "large-defect-collider.git" in step.get("run", "")]
    assert step["if"] == "matrix.collider"
    assert re.search(r"large-defect-collider\.git [0-9a-f]{40}$", step["run"], re.MULTILINE)


def test_every_referenced_repository_path_exists():
    missing = []
    for lane in ci_lanes.LANES:
        for command in lane.commands:
            for token in shlex.split(command):
                path = token.split("::", 1)[0].removeprefix("--ignore=")
                if re.match(r"^(code|model|tools|evidence|Lean)/", path) and "$" not in path and "{" not in path:
                    if not (ROOT / path).exists():
                        missing.append((lane.name, path))
    assert not missing


def _einstein_lanes():
    return [lane for lane in ci_lanes.LANES if lane.name.startswith("einstein_")]


def test_einstein_lanes_own_every_matched_test_once_on_model_pins():
    lanes = _einstein_lanes()
    assert len(lanes) == 6 and all(lane.profile == "model" for lane in lanes)
    root = Path("code/matched_einstein_limit")
    existing = {p.relative_to(ROOT) for p in (ROOT / root).rglob("test_*.py")}
    # Previously unseen directories must also be selected, including one at the
    # repository package root and one under a carved-out expensive subpackage.
    future = {root / "future" / "test_future.py",
              root / "source_implication/directional_stress/regional_modular/future/test_future.py",
              root / "source_implication/directional_stress/regional_modular/station_memories/test_future.py"}
    owners = {p: [] for p in existing | future}
    for lane in lanes:
        assert lane.env == {**ci_lanes.CODE, **ci_lanes.BLAS1}
        (command,) = lane.commands
        tokens = shlex.split(command)
        assert tokens[:6] == ["python", "-m", "pytest", "-q", "-W", "error"]
        paths = [Path(t) for t in tokens[6:] if not t.startswith("--ignore=")]
        excluded = [Path(t.removeprefix("--ignore=")) for t in tokens[6:] if t.startswith("--ignore=")]
        for test in owners:
            hierarchy = {test, *test.parents}
            if hierarchy.intersection(paths) and not hierarchy.intersection(excluded):
                owners[test].append(lane.name)
    assert all(len(names) == 1 for names in owners.values()), owners
    assert set(n for names in owners.values() for n in names) == {lane.name for lane in lanes}
    assert not any("code/matched_einstein_limit" in command for lane in ci_lanes.LANES
                   if not lane.name.startswith("einstein_") for command in lane.commands)


def test_original_einstein_lane_replays_every_suite(monkeypatch, capsys):
    monkeypatch.setattr(sys, "argv", ["ci_lanes.py", "list", "--lane", "matched_einstein_limit"])
    ci_lanes.main()
    listing = capsys.readouterr().out
    for lane in _einstein_lanes():
        assert listing.count(lane.name) == 1
