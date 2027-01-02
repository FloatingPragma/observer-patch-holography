"""Verify the local packet and replay the published pilot in a clean directory.

PREREG.json lists the files hashed for the bounded replay. A fresh native
acquisition requires the full law subtree at the pinned RER commit.
"""

from hashlib import sha256
import json
from pathlib import Path
import shutil
import subprocess
import sys
from time import monotonic
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
ROADMAP = Path("openwave/xperiments/m10_oph/research/m10_roadmap.md")


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def verify():
    terms = json.loads((HERE / "PREREG.json").read_text())
    for filename, expected in terms["terms_sha256"].items():
        assert digest(HERE / filename) == expected, filename
    review = json.loads((HERE / "REVIEW.json").read_text())
    assert terms["source_commit"] == review["source_commit"]
    assert review["openwave"] == terms["upstream_commit"]
    assert review["row"] == "HOLD" and not review["filed"]
    # The earlier pass is historical. It never certifies the revised hashes.
    assert review["previous_review"]["sha256"] != review["sha256"]
    for name, expected in review["sha256"].items():
        if name == "PR.md after Proposed registration text":
            body = (
                (HERE / "PR.md")
                .read_bytes()
                .split(b"## Proposed registration text\n\n")
            )
            assert len(body) == 2 and sha256(body[1]).hexdigest() == expected
        else:
            assert digest(HERE / name) == expected, name
    checked = set()
    for entry in (HERE / "MANIFEST.sha256").read_text().splitlines():
        expected, name = entry.split("  ", 1)
        assert name not in checked and digest(HERE / name) == expected, name
        checked.add(name)
    present = {
        p.name for p in HERE.iterdir() if p.is_file() and not p.name.startswith(".")
    }
    assert checked == present - {"MANIFEST.sha256"}
    with TemporaryDirectory() as folder:
        dest = Path(folder)
        for name, expected in terms["sha256"].items():
            original = ROOT / terms["law"] / name
            assert digest(original) == expected, name
            target = dest / name
            target.parent.mkdir(exist_ok=True, parents=True)
            shutil.copyfile(original, target)
        work = dest / "openwave/anchor_test"
        deadline = monotonic() + terms["plan"]["timeout_seconds"]
        result = b""
        for script in ("collision.py", "restoration.py"):
            result += subprocess.run(
                [sys.executable, "-IBS", script],
                cwd=work,
                check=True,
                capture_output=True,
                timeout=deadline - monotonic(),
            ).stdout
        assert result == (HERE / "OUTPUT.txt").read_bytes()
        prior = HERE / "../../4/level_indexed_repair/registration.patch"
        assert digest(prior) == terms["prior_patch_sha256"]
        if len(sys.argv) == 2:
            # Only copy the roadmap. Never write to the upstream checkout.
            root = Path(sys.argv[1]).resolve()
            assert digest(root / ROADMAP) == terms["upstream_roadmap_sha256"]
            mirror = dest / "draft"
            (mirror / ROADMAP.parent).mkdir(parents=True)
            shutil.copyfile(root / ROADMAP, mirror / ROADMAP)
            subprocess.run(
                ["git", "apply", "--whitespace=error", str(prior)],
                cwd=mirror,
                check=True,
            )
            assert digest(mirror / ROADMAP) == terms["intermediate_roadmap_sha256"]
            patch = str(HERE / "registration.patch")
            for flags in (["--check"], []):
                subprocess.run(
                    ["git", "apply", "--whitespace=error", *flags, patch],
                    cwd=mirror,
                    check=True,
                )
            subprocess.run(
                [
                    sys.executable,
                    "-IBS",
                    str(root / "dev_docs/utils/check_roadmaps.py"),
                    str(mirror / ROADMAP),
                ],
                cwd=mirror,
                check=True,
            )
    print(
        "Hashes and exact OW-02 pilot receipt verified. No upstream or award run performed."
    )


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) > 2:
        raise SystemExit("Use python3 -IBS check.py [path-to-openwave]")
    verify()
