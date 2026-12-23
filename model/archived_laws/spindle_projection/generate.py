"""Settle and deliver the three complete Collider arms into new directories."""

from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import shutil
import subprocess

HERE = Path(__file__).parent
KEYS = [f"L2-{s}" for s in range(40131002, 40514003, 1000)]
ARMS = ("projection", "spindle", "loom")
REVISION = "b07fd7d1359da63afd2a4ce163e7583ede3d5e72"
WEAVE = "a1cbf098cc157529b86288aedc337391824799b710d46ca1003a39167cc78db9"


def install(ldc, root):
    git = ["git", "-C", ldc]
    if (
        subprocess.check_output(git + ["rev-parse", "HEAD"], text=True).strip()
        != REVISION
    ):
        raise ValueError("different Collider")
    subprocess.run(
        git + ["diff", "--exit-code", "HEAD", "--", "tools", "docs/kernel"], check=True
    )
    root.mkdir(exist_ok=False, parents=True)
    overlay = root / "projection" / "overlay"
    for folder in ("tools", "docs/kernel"):
        shutil.copytree(ldc / folder, overlay / folder)
    path = overlay / "docs/kernel/weave.js"
    code = path.read_text()
    old = "      this.word.set(PLUS, 10 * i);"
    if sha256(code.encode()).hexdigest() != WEAVE or code.count(old) != 1:
        raise ValueError("different memory")
    path.write_bytes(
        code.replace(old, (HERE / "retain.js").read_text().rstrip()).encode()
    )
    return sha256(path.read_bytes()).hexdigest()


REPLICATION = [f"L2-{s}" for s in range(41131002, 41514003, 1000)]


def generate(ldc, root, workers, replication=False):
    digest = install(ldc, root)
    keys, run = (REPLICATION, "single") if replication else (KEYS, "matched")

    def launch(part):
        with (root / f"{part}.log").open("w") as stream:
            subprocess.run(
                ["node", HERE / "settle.mjs", ldc, root, run, *keys[part::workers]],
                check=True,
                stdout=stream,
            )

    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(launch, range(workers)))
    print("weave.js", digest)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("ldc", type=Path)
    p.add_argument("root", type=Path)
    p.add_argument("--workers", type=int, default=5)
    p.add_argument("--replication", action="store_true")
    opt = p.parse_args()
    generate(opt.ldc.resolve(), opt.root.resolve(), opt.workers, opt.replication)
