"""Reprice a completed reply at two controlled spending boundaries."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
trial = run_path(str(HERE / "acquire.py"))["native_trial"]
buyer = run_path(
    str(
        HERE.parents[5]
        / "particle_identification/energy/recoil/equal_impulse/incoming/common_ruler/acquire.py"
    )
)["survey"]
F, R = 62737, 62742


def measure(bank, ix, roster, reverse, wait):
    del reverse, wait
    out = {}
    edge = [F, R]
    names = {i: u for u, i in ix.items()}

    def expanded(points):
        return sorted(
            set(points) | {names[int(j)] for u in points for j in bank.near[ix[u]]}
        )

    for title, inside in (("pair", edge), ("collar", expanded(edge))):
        watched = expanded(inside)
        out[title] = {
            "chart": {
                u: [
                    [names[int(j)] for j in a[ix[u]]]
                    for a in (bank.near, bank.priority)
                ]
                for u in watched
            },
            "books": {},
        }

        def buy(u, n):
            return buyer(bank, inside, watched, ix, u, n)

        books = out[title]["books"]
        books["zero"] = buy(None, 0)
        for u in edge:
            for n in (96, 384):
                books[f"{u}/{n}"] = buy(u, n)
    return out


def run():
    archive = json.loads(gzip.decompress((HERE / "survey.json.gz").read_bytes()))
    for key, old in archive.items():
        rev, gap, arm, wait = key.split("/")
        if arm == "three" and wait != "plain":
            row = trial(
                ("three", int(gap), 1, 52, int(rev), "last", arm),
                wait,
                survey=measure,
                blind=True,
            )
            assert all(
                json.loads(json.dumps(row[k])) == old[k]
                for k in ("books", "early", "authored", "chart")
            )
            yield key, row["cuts"]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates missing books.")
    payload = json.dumps(dict(run()), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "aperture.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(payload, mtime=0))
    assert payload == gzip.decompress(path.read_bytes())
