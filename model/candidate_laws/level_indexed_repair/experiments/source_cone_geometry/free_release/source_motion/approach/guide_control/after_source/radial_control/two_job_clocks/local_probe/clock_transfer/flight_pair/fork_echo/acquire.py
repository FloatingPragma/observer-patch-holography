"""Put two optical requests on the unchanged paired-flight traffic."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
FLIGHT = run_path(str(HERE.parent / "acquire.py"))


def capture(width, mode, gate, on_return=None):
    def measure(stage, paths, origin, landmarks, loc, reg, words, clock):
        import continuation

        if origin != 15:
            return None
        _, _, y, _, o = landmarks
        (k,) = [h for h in reg(o)["incoming"] if h % 10**6 == 788063]
        pilot = reg(o)["incoming"].index(k) + 3
        from_o = reg(y)["incoming"].index(o) + 3
        from_y = reg(o)["incoming"].index(y) + 3
        source, mirror = loc(o), loc(y)
        original = continuation.reserve
        surveys = []

        def equipped(parent, grants):
            run = original(parent, grants)
            if (
                parent is not stage
                or not isinstance(grants, dict)
                or grants.get(mirror) != 32
            ):
                return run
            km = 0
            detected = False
            observation = {}
            surveys.append(observation)
            advance = run.advance

            def tick(limit=-1, reverse=False):
                nonlocal km, detected
                assert limit == 1 and not reverse
                if mode != "no-launch" and km >= gate:
                    run.mask[source] |= 16
                # The shutter only touches the new code on Y's issuing lane.
                saved = int(run.mask[mirror]) & 16
                if (int(run.progress[0]) - mirror) % 2 == 0 and (
                    not detected or mode == "no-reflection"
                ):
                    run.mask[mirror] &= 15
                before_o = int(run.credit[source] + run.debit[source])
                before_y = int(run.credit[mirror] + run.debit[mirror])
                result = advance(limit, reverse)
                run.mask[mirror] |= saved
                for w in run.words(source)[before_o:]:
                    km += int(w) % 8 == pilot
                    if (
                        on_return is not None
                        and not observation
                        and int(w) % 8 == from_y
                        and int(w) & 128
                    ):
                        assert detected
                        observation.update(
                            on_return(
                                run, paths, landmarks, loc, reg, words, clock, stage
                            )
                        )
                for w in run.words(mirror)[before_y:]:
                    if int(w) % 8 == from_o and int(w) & 128:
                        detected = True
                return result

            run.advance = tick
            return run

        with patch.object(continuation, "reserve", equipped):
            result = FLIGHT["measure"](
                stage, paths, origin, landmarks, loc, reg, words, clock
            )
        if on_return is not None:
            for row, survey in zip(result["runs"].values(), surveys, strict=True):
                assert survey
                row["survey"] = survey
        return result

    data = FLIGHT["NATIVE"]["acquire"](width, 0, timed=measure, timed_after_two=True)
    return {
        g: {occ: r["trials"]["15/2"]["timing"] for occ, r in study.items()}
        for g, study in data["trials"].items()
    }


def expose(width, mode, gate):
    read = run_path(str(HERE.parent / "read.py"))
    base = read["load"](HERE.parent / "books.json.gz")[str(width)]["trials"]
    trial = capture(width, mode, gate)
    masks = bytes(n & 127 for n in range(256))
    records = {}
    for guide, sources in trial.items():
        for occ, case in sources.items():
            previous = base[guide][str(occ)]
            assert (
                case["members"] == previous["members"]
                and case["drivers"] == previous["drivers"]
            )
            for name, book in case["runs"].items():
                old = previous["runs"][name]
                assert (
                    old["prior"] == book["prior"]
                    and old["costs"] == book["costs"]
                    and old["land"] == book["land"]
                )
                assert set(old["words"]) == set(book["words"])
                assert all(
                    bytes.fromhex(v).translate(masks)
                    == bytes.fromhex(old["words"][h]).translate(masks)
                    for h, v in book["words"].items()
                )
                records[f"{guide}/{occ}/{name}"] = book["words"]
    return records


if __name__ == "__main__":
    args = set(sys.argv[1:])
    if (
        not __debug__
        or args - {"--record", "--held", "--blank", "--mute", "--second"}
        or {"--blank", "--mute"} <= args
    ):
        raise SystemExit(
            "Use one of --held, --blank or --mute; add --record only for a new acquisition."
        )
    width = 18 if "--held" in args else 14
    mode = (
        "no-launch"
        if "--blank" in args
        else "no-reflection"
        if "--mute" in args
        else "both"
    )
    gate = 39 if "--second" in args else 1
    data = json.dumps(
        expose(width, mode, gate), separators=(",", ":"), sort_keys=True
    ).encode()
    path = HERE / f"{width}-{mode}-{gate}.json.gz"
    if "--record" in args:
        with path.open("xb") as stream:
            stream.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print(width, mode, "all paired work and survey settings reproduced")
