"""Verify outer downloads after signing. Keep this independent receipt outside the signed subtree."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
import re
from pathlib import Path, PurePosixPath
import subprocess
import sys
import tempfile
from urllib.parse import unquote, urlsplit
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
OUT = HERE.parent


def verify(k, expected):
    dest = OUT / "packages" / f"OW-{k}.zip"
    assert sha256(dest.read_bytes()).hexdigest() == expected
    with (
        tempfile.TemporaryDirectory(prefix="oph-outer-review-") as tmp,
        ZipFile(dest) as z,
    ):
        members = z.namelist()
        assert len(members) == len(set(members))
        name = f"OW-{k}"
        extracted = Path(tmp) / name
        assert all(
            not PurePosixPath(p).is_absolute()
            and ".." not in PurePosixPath(p).parts
            and p.startswith(name + "/")
            for p in members
        )
        manifest = z.read(name + "/MANIFEST.sha256").decode().splitlines()
        sha = {
            parts[1]: parts[0] for line in manifest if (parts := line.split("  ", 1))
        }
        assert len(sha) == len(manifest)
        assert {name + "/" + n for n in sha} | {name + "/MANIFEST.sha256"} == set(
            members
        )
        fp = next(s for s in sha if s.endswith("active_sources/FROZEN.json"))
        rev = fp.replace("/FROZEN.json", "/review/REVIEW.json")
        assert sha[fp] == sha256((OUT / "FROZEN.json").read_bytes()).hexdigest()
        assert sha[rev] == sha256((HERE / "REVIEW.json").read_bytes()).hexdigest()
        prefix = fp.rsplit("/", 1)[0]
        scientific = json.loads(z.read(f"{name}/{prefix}/SOURCE.json"))
        current = json.loads(z.read(f"{name}/{fp}"))
        review = json.loads(z.read(f"{name}/{rev}"))
        for n, h in scientific["files_sha256"].items():
            assert sha[n] == h
        for n, h in current["shared"].items():
            if n not in {"README.md", "release.py", "SCIENCE.bundle"}:
                assert sha[f"{prefix}/{n}"] == h
        for n, h in review["checked_files_sha256"].items():
            assert sha[f"{prefix}/review/{n}"] == h
        increments = json.loads((HERE / "source-replay.json").read_bytes())["bundles"]
        for f, study in (
            ("00-gravity", "science"),
            ("01-premises", "premise-tests"),
            ("02-observers", "observer-records"),
            ("03-physical", "physical-observables"),
            ("04-active", "active-sources"),
        ):
            assert sha[f"source/{f}.bundle"] == increments[study]
        for n, signature in sha.items():
            assert sha256(z.read(name + "/" + n)).hexdigest() == signature
        z.extractall(tmp)
        home = (extracted / fp).parent
        link_count = 0
        prose = [
            extracted / "README.md",
            home / "CLAIMS.md",
            home / "SOURCE.md",
            home / "review/REVIEW.md",
            *sorted(home.glob("OW-*/FILING.md")),
        ]
        for page in prose:
            for link in re.findall(r"\]\(([^)\s]+)\)", page.read_text()):
                ref = urlsplit(link.strip("<>"))
                if ref.scheme or ref.netloc or not ref.path:
                    continue
                target = (page.parent / unquote(ref.path)).resolve()
                assert target.is_relative_to(extracted) and target.is_file(), (
                    page,
                    link,
                )
                link_count += 1
        calls = {}
        for app in (
            "current.py",
            "physical_observables.py",
            "observer_records.py",
            "premises.py",
            "headline.py",
        ):
            result = subprocess.run(
                [sys.executable, "-I", "-B", app], cwd=extracted, capture_output=True
            )
            if result.returncode:
                raise RuntimeError((k, app, result.stderr.decode()[-1000:]))
            calls[app] = sha256(result.stdout).hexdigest()
    return dict(
        row=k,
        sha256=expected,
        contents=len(members),
        local_references=link_count,
        entrypoints=calls,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--rows", nargs="+", default=["19", "26", "27", "28"])
    args = p.parse_args()
    d = json.loads((OUT / "DELIVERY.json").read_bytes())
    with ThreadPoolExecutor(2) as ex:
        res = list(
            ex.map(lambda k: verify(k, d["archives"]["OW-" + k + ".zip"]), args.rows)
        )
    print(json.dumps(res, indent=2))
