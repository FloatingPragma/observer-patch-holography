"""Check unseen Collider settlements with integer sampling and the native v1 service."""

from hashlib import sha256
import json
from pathlib import Path
import sys

from .. import law, network
from .cancel import opening


def verify(lines, prediction):
    from .cancel import local_table

    table = local_table()
    if [list(row) for row in table] != prediction["table"]:
        raise ValueError("The recovered response table disagrees with A1")
    count = 0
    digest = sha256()
    for line in lines:
        seed, expected, obs = json.loads(line)
        if seed != 44080000+count:
            raise ValueError("Unexpected booking")
        start = opening(table, 80, seed)
        pages, logs, _, _ = law.run(1, start, order=count % 3)
        if network.digest(pages, logs) != expected:
            raise ValueError(f"Different journal for {seed}")
        for h in (0, 79):
            actual = [[[page.q, page.w] for page in logs[h][-1][i][0]] for i in range(80)]
            if actual != obs:
                raise ValueError(f"Different observer at {h} for {seed}")
        digest.update(line.rstrip(b"\r\n") + b"\n")
        count += 1
    return count, digest.hexdigest()


if __name__ == "__main__":
    here = Path(__file__).parent
    with Path(sys.argv[1]).open("rb") as stream:
        result = verify(stream, json.loads((here / "forecast.json").read_text()))
    if result != (512, json.loads((here / "results.json").read_text())["digest"]):
        raise SystemExit("Incorrect series")
    print("512 Janus books agree with the integer sampler", result[1])
