"""Validate the two unfiled OpenWave diffs against a local copy of the named public Git commit."""

import argparse
import ast
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile


HERE = Path(__file__).resolve().parent
PREVIEW = HERE.parent / "upstream_preview"
AUTHORITY = json.loads((HERE.parent / "UPSTREAM_RECEIPT.json").read_text())
ROW_DIR = HERE.parents[1]
FOLDER = "openwave/xperiments/m10_oph/research/"


def main(repository):
    def upstream(*args):
        return subprocess.check_output(["git", "-C", repository, *args])

    base = AUTHORITY["upstream"]
    expectation = json.loads((PREVIEW / "VERIFICATION.json").read_text())
    official_sources = AUTHORITY["source_sha256"]
    for name, digest in official_sources.items():
        assert sha256(upstream("show", base + ":" + name)).hexdigest() == digest, name
    # The official word counter expects a real matrix cell with its status
    # label and <br> separators. Import only that pure routine and its regexes.
    tree = ast.parse(upstream("show", base + ":dev_docs/utils/check_models_md.py"))
    tree.body = [
        n
        for n in tree.body
        if (isinstance(n, ast.FunctionDef) and n.name == "prose_words")
        or (
            isinstance(n, ast.Assign)
            and isinstance(n.targets[0], ast.Name)
            and n.targets[0].id in {"TAG", "LINK"}
        )
    ]
    words = {"re": re}
    exec(compile(tree, "OpenWave/check_models_md.py", "exec"), words)
    out = {
        "base": base,
        "governing_source_digests_verified": len(official_sources),
        "patches": {},
    }
    with tempfile.TemporaryDirectory() as root:
        repo = Path(root) / "git"
        subprocess.run(["git", "init", "--quiet", "--bare", str(repo)], check=True)
        obj = (
            upstream("rev-parse", "--path-format=absolute", "--git-path", "objects")
            .decode()
            .strip()
        )
        env = {
            **os.environ,
            "GIT_ALTERNATE_OBJECT_DIRECTORIES": obj,
            "GIT_TERMINAL_PROMPT": "0",
        }

        def git(*args):
            return subprocess.check_output(
                ["git", "--git-dir", str(repo), *args], env=env
            )

        git("read-tree", base)
        for filename, label in (
            ("01-task.patch", "registration_tree"),
            ("02-reproductions.patch", "evidence_tree"),
        ):
            path = PREVIEW / filename
            digest = sha256(path.read_bytes()).hexdigest()
            assert digest == expectation["patch_sha256"][filename]
            git("apply", "--cached", "--check", str(path))
            git("apply", "--cached", str(path))
            tree = git("write-tree").decode().strip()
            assert tree == expectation[label]
            out["patches"][filename] = {"sha256": digest, "result_tree": tree}

        paths = git("diff", "--cached", "--name-only", base).decode().splitlines()
        assert all(p.startswith(FOLDER) for p in paths)
        assert "MODELS.md" not in paths
        assert git("show", ":MODELS.md") == upstream("show", base + ":MODELS.md")
        out["changed_paths_in_two_diffs"] = len(paths)
        out["official_matrix_byte_identical"] = True
        out["verified_material_per_row"] = {}
        out["official_cell_prose_words"] = {}
        for row in (19, 26, 27, 28):
            lab = f"m10_5_ow{row}"
            packet = ROW_DIR / f"row_{row}/submission"
            names = [
                "headline.py",
                "RECEIPT.json",
                *sorted(p.name for p in packet.glob("inputs*")),
            ]
            for name in names:
                assert (
                    git("show", ":" + FOLDER + f"scripts/{lab}/{name}")
                    == (packet / name).read_bytes()
                )
            assert (
                git("show", ":" + FOLDER + f"data/{lab}_reproduction.json")
                == (packet / "RECEIPT.json").read_bytes()
            )
            cell = git("show", ":" + FOLDER + f"findings/{lab}_cell_draft.md").decode()
            local = (packet / "CELL.md").read_text().strip()
            assert local.split("\n")[0] in cell
            normalized = "🚧 [not yet tested]<br>" + "<br>".join(local.split("\n\n"))
            count = len(words["prose_words"](normalized))
            assert count <= 65
            out["official_cell_prose_words"][row] = count
            method = git(
                "show", ":" + FOLDER + f"findings/{lab}_method_note.md"
            ).decode()
            assert "**Scope**:" in method
            assert "https://floatingpragma.ai/oph/simulation/" in method
            # Every relative hyperlink in both translated documents resolves inside the preview.
            from posixpath import normpath

            for doc in (cell, method):
                for link in re.findall(r"\[[^\n\]]+\]\(([^)\s]+)\)", doc):
                    name = link.split("#")[0]
                    if not name or "://" in name:
                        continue
                    target = normpath(FOLDER + "findings/" + name)
                    git("cat-file", "-e", ":" + target)
            out["verified_material_per_row"][row] = names
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "upstream_checkout",
        help="Path to a copy of the pinned OpenWave commit and objects.",
    )
    main(cli.parse_args().upstream_checkout)
