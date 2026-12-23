"""Fresh full Collider trials for the interchanged analyser."""

from argparse import ArgumentParser
from pathlib import Path
import subprocess
from concurrent.futures import ThreadPoolExecutor

from ...spindle_projection import generate
from . import records

KEYS = records.panel.KEYS + records.replay.KEYS


def settle(ldc, root, workers, keys=KEYS):
    git = ["git", "-C", ldc]
    if (
        subprocess.check_output(git + ["rev-parse", "HEAD"], text=True).strip()
        != generate.REVISION
    ):
        raise ValueError("unrecognized Collider")
    subprocess.run(
        git + ["diff", "--exit-code", "HEAD", "--", "tools", "docs/kernel"], check=True
    )
    if workers < 1:
        raise ValueError("need a worker")
    root.mkdir(exist_ok=False, parents=True)

    def launch(part):
        with (root / f"{part}.log").open("w") as stream:
            subprocess.run(
                [
                    "node",
                    Path(__file__).with_name("detector.mjs"),
                    ldc,
                    root,
                    *keys[part::workers],
                ],
                check=True,
                stdout=stream,
            )

    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(launch, range(workers)))


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("ldc", type=Path)
    cli.add_argument("root", type=Path)
    cli.add_argument("--workers", type=int, default=3)
    opt = cli.parse_args()
    settle(opt.ldc.resolve(), opt.root.resolve(), opt.workers)
