"""Verify the exact separate OW-08 preparation; no network or source execution."""

import argparse
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXTERNAL = {
    "MANIFEST.sha256", "REVIEW.md", "REVIEW.json",
    "PUBLICATION.json", "publication.bundle",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_manifest(root, name):
    entries = {}
    for line in (root / name).read_text().splitlines():
        value, relative = line.split("  ", 1)
        path = (root / relative).resolve()
        require(path.is_relative_to(root) and path.is_file(), "Missing or escaped file: " + relative)
        require(relative not in entries, "Duplicate manifest entry: " + relative)
        require(digest(path) == value, "Changed file: " + relative)
        entries[relative] = value
    require(entries, "Empty manifest")
    return entries


def check(root, require_review=True):
    root = root.resolve()
    manifest = verify_manifest(root, "MANIFEST.sha256")
    actual = {
        p.relative_to(root).as_posix()
        for p in root.rglob("*")
        if p.is_file()
        and not any(part in ("__pycache__", ".pytest_cache") for part in p.parts)
        and p.name != ".DS_Store"
    }
    require(set(manifest) == actual - EXTERNAL, "Manifest does not cover the complete payload")
    science = verify_manifest(root, "EVIDENCE.sha256")
    status = json.loads((root / "STATUS.json").read_text())
    transition = json.loads((root / "PIN_TRANSITION.json").read_text())
    require(status["requested_rows"] == ["OW-08"], "Preparation requests another row")
    require(transition["requested_new_rows"] == ["OW-08"], "Pin transition requests another row")
    awards = [r["id"] for r in transition["row_plan"] if r["proposed_mark_if_accepted"] == "✅"]
    require(awards == ["OW-08"], "Unexpected proposed award")
    require(len(transition["row_plan"]) == 31, "Incomplete pin disposition")
    prefix = "openwave/xperiments/m10_oph/"
    platform = [p for p in (root / "upstream").rglob("*") if p.is_file()]
    require(len(platform) == 8, "Unexpected upstream path count")
    require(all(p.relative_to(root / "upstream").as_posix().startswith(prefix) for p in platform),
            "Upstream change escapes the M10 column")
    binding = json.loads((root / "upstream" / prefix / "research/data/m10_5_packet.json").read_text())
    require(binding["evidence_manifest_sha256"] == digest(root / "EVIDENCE.sha256"),
            "Upstream reader binds different evidence")
    require(binding["evidence_files"] == len(science), "Evidence census mismatch")
    if require_review:
        review = json.loads((root / "REVIEW.json").read_text())
        require(review["payload_manifest_sha256"] == digest(root / "MANIFEST.sha256"),
                "Review does not bind this payload")
        require(review["review_markdown_sha256"] == digest(root / "REVIEW.md"),
                "Review text changed")
    publication_path = root / "PUBLICATION.json"
    if publication_path.exists():
        publication = json.loads(publication_path.read_text())
        require(publication["payload_manifest_sha256"] == digest(root / "MANIFEST.sha256"),
                "Publication binds another payload")
        require(publication["review_json_sha256"] == digest(root / "REVIEW.json"),
                "Publication binds another review")
        require(publication["source_commit"] == status["source_commit"],
                "Publication binds another scientific source")
        require(publication["bundle_sha256"] == digest(root / "publication.bundle"),
                "Publication bundle changed")
    else:
        require(not (root / "publication.bundle").exists(), "Bundle lacks a publication receipt")
    return {"payload_files": len(manifest), "scientific_files": len(science),
            "upstream_files": len(platform), "requested_rows": ["OW-08"],
            "filing_status": status["filing_status"], "submittable": status["submittable"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--require-ready", action="store_true")
    args = parser.parse_args()
    result = check(HERE)
    print(json.dumps(result, indent=2))
    if args.require_ready and not result["submittable"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
