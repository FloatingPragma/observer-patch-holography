"""Purchase the surveyed ranges when Y first issues its marked answer."""

from pathlib import Path
from runpy import run_path
from unittest.mock import patch
import argparse
import gzip
import json

HERE = Path(__file__).resolve().parent
EQUIPMENT = run_path(str(HERE.parent / "acquire.py"))
FLIGHT = EQUIPMENT["FLIGHT"]


def acquire(gate, *, include_pilot=False, extra_home=None):
    ordinary_measure = FLIGHT["measure"]
    surveys = []

    def watch(stage, paths, origin, landmarks, loc, reg, words, clock):
        import continuation

        c, p, y, f, o = landmarks
        homes = [y, f, o, p]
        if include_pilot:
            (payer,) = [h for h in reg(o)["incoming"] if h % 10**6 == 788063]
            homes.append(payer)
        if extra_home is not None:
            assert extra_home not in homes
            homes.append(extra_home)
        watched = sorted(set(homes).union(*(reg(h)["doors"] for h in homes)))
        background = [loc(h) for h in paths if h != 15]
        if not int(stage.stock[loc(c)]):
            background.append(loc(c))
        # This reserve already includes the optical shutter. Wrap the issued
        # visit from outside it so the measured trigger is Y's marked word.
        reserve = continuation.reserve
        group = []
        surveys.append(group)

        def intercept(parent, grants):
            run = reserve(parent, grants)
            if (
                parent is not stage
                or not isinstance(grants, dict)
                or grants.get(loc(y)) != 32
            ):
                return run
            reading = {}
            group.append(reading)
            advance = run.advance

            def tick(limit=-1, reverse=False):
                previous = sum(clock(run, y))
                result = advance(limit, reverse)
                if reading:
                    return result
                for j, w in enumerate(run.words(loc(y))[previous:], previous + 1):
                    if int(w) & 128 and int(w) % 8 < 3:

                        def buy(h, dose):
                            budget = background + ([] if h is None else [loc(h)] * dose)
                            copy = reserve(run, budget)
                            continuation.advance_reserved(copy, budget)
                            assert copy.settled and copy.remaining == run.remaining
                            return {
                                str(h): copy.words(loc(h))[sum(clock(run, h)) :]
                                .tobytes()
                                .hex()
                                for h in watched
                            }

                        reading.update(
                            members=homes,
                            issue=j,
                            cut=list(clock(run, y)),
                            local={
                                str(h): [int(run.hand[loc(h)]), *clock(run, h)]
                                for h in watched
                            },
                            blank=buy(None, 0),
                            columns={
                                str(dose): {str(h): buy(h, dose) for h in homes}
                                for dose in (96, 192)
                            },
                        )
                        return result
                return result

            run.advance = tick
            return run

        with patch.object(continuation, "reserve", intercept):
            return ordinary_measure(
                stage, paths, origin, landmarks, loc, reg, words, clock
            )

    with patch.dict(FLIGHT, measure=watch):
        data = EQUIPMENT["capture"](14, "both", gate)
    output = {}
    it = iter(surveys)
    for guide, sources in data.items():
        for occ, case in sources.items():
            readings = next(it)
            for (name, book), r in zip(case["runs"].items(), readings, strict=True):
                y = str(case["members"][2])
                full = bytes.fromhex(book["prior"][y] + book["words"][y])
                lo = len(bytes.fromhex(book["prior"][y]))
                assert r["issue"] == next(
                    j for j, w in enumerate(full, 1) if j > lo and w & 128 and w % 8 < 3
                )
                output[f"{guide}/{occ}/{name}"] = r
    assert next(it, None) is None and len(output) == 32
    return output


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("gate", type=int, choices=[21, 39])
    cli.add_argument("--record", action="store_true")
    opts = cli.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = json.dumps(
        acquire(opts.gate), sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / f"ports-{opts.gate}.json.gz"
    if opts.record:
        with path.open("xb") as file:
            file.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print(
        opts.gate,
        "four-station purchases at the first marked reply on 32 trials",
        flush=True,
    )
