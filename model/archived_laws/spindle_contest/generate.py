"""Install only the hand comparison into two private Collider copies."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import shutil
import subprocess
from ..spindle_projection.generate import REVISION, WEAVE

HERE = Path(__file__).parent
KEYS = [f"L2-{s}" for s in range(42131002, 42194003, 1000)]
ARMS = {"two": 2, "one": 1}


def install(ldc, root):
    git = ["git", "-C", ldc]
    if (
        subprocess.check_output(git + ["rev-parse", "HEAD"], text=True).strip()
        != REVISION
    ):
        raise ValueError("wrong Collider")
    subprocess.run(
        git + ["diff", "--exit-code", "HEAD", "--", "tools", "docs/kernel"], check=True
    )
    root.mkdir(parents=True)
    for name, pairs in ARMS.items():
        overlay = root / name / "overlay"
        for path in ("tools", "docs/kernel"):
            shutil.copytree(ldc / path, overlay / path)
        memory = overlay / "docs/kernel/weave.js"
        src = memory.read_text()
        if sha256(src.encode()).hexdigest() != WEAVE:
            raise ValueError("unexpected kernel")
        start = src.index("  // read(ask)")
        stop = src.index("  // The Weave delivery advance", start)
        replacement = (HERE / "contest.js").read_text().replace("PAIRS", str(pairs))
        memory.write_bytes(
            (src[:start] + replacement.rstrip() + "\n\n" + src[stop:]).encode()
        )
        print(name, sha256(memory.read_bytes()).hexdigest())


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("ldc", type=Path)
    p.add_argument("root", type=Path)
    opt = p.parse_args()
    root = opt.root.resolve()
    install(opt.ldc.resolve(), root)
    with (root / "progress.log").open("w") as stream:
        subprocess.run(
            ["node", HERE / "settle.mjs", root, *KEYS], stdout=stream, check=True
        )
