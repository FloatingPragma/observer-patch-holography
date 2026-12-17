"""One-way stages. Use check.py for a non-writing replay."""

import secrets
import sys

from .source import SEED, holdout, local, panels, read, register, save
from .transfer import digests, freeze, predict


def inputs(seed):
    reg, seen = register()
    new = panels(reg, seed)
    return {
        "registration": reg,
        "counts": local(reg, seen, SEED) | local(reg, new, SEED + 1),
    }


def hidden(seed):
    reg, seen = register()
    return holdout(reg, seen | panels(reg, seed), SEED + 2)


def run(stage):
    if stage == "freeze":
        save("frozen.json", freeze())
        return
    assert freeze() == read("frozen.json")
    if stage == "sample":
        seed = secrets.randbits(64)
        save("seed.json", {"seed": str(seed)})
        save("local.json", inputs(seed))
    elif stage == "forecast":
        data = read("local.json")
        save("forecast.json", predict(data["registration"], data["counts"]))
        save(
            "seal.json",
            digests(["frozen.json", "seed.json", "local.json", "forecast.json"]),
        )
    elif stage == "held":
        assert read("seal.json") == digests(read("seal.json"))
        save("held.json", hidden(int(read("seed.json")["seed"])))
    else:
        raise ValueError(stage)


if __name__ == "__main__":
    run(sys.argv[1])
