"""Compare two source preparations with identical shared probabilities against the paid ruler."""

from fractions import Fraction
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CONSENSUS = HERE.parents[1]
survey = run_path(str(CONSENSUS / "boundary_survey/read.py"))


def load(path):
    return json.loads(path.read_text())


def main():
    joint = load(CONSENSUS / "volume_variation/joint.json")
    gates = load(HERE / "readings.json")
    geometry = load(CONSENSUS / "boundary_survey/readings.json")["doses"]
    for arm, record in gates.items():
        pairs = list(zip(joint[arm]["4"], joint[arm]["43"], strict=True))
        assert len(set(pairs)) == 8
        uniform_pair = [Fraction(1, 8 * pairs.count(pair)) for pair in pairs]
        native = [Fraction() for _ in range(16)]
        for gate, members in record["gateMembership"].items():
            d = len({pairs[i] for i in members})
            for i in members:
                native[i] = Fraction(d, 8 * len(members))
        # The baseline gate for the source uses the annular four-way menu.
        # Its two shared probabilities follow by grouping the paid events.
        assert sum(native) == sum(uniform_pair) == 1
        delta = [a - b for a, b in zip(native, uniform_pair, strict=True)]
        assert {i: 32 * v for i, v in enumerate(delta) if v} == {
            8: 1,
            9: 1,
            12: -1,
            13: -1,
        }
        assert all(sum(delta[i] for i in cell) == 0 for cell in record["sharedCells"])
        for dose in (48, 96):
            rad = geometry[str(dose)]["arms"][arm]["radicands"]
            if arm == "annulus":
                # The entire distribution of these shape data is preserved.
                assert rad["8"] == rad["12"] and rad["9"] == rad["13"]
                print(arm, dose, "shape distributions identical")
                continue
            area = [Fraction(), Fraction()]
            volume = area.copy()
            for m, diff in enumerate(delta):
                if not diff:
                    continue
                faces, tetra = rad[str(m)]
                bounds = [survey["root_interval"](n, 2 * dose**2) for n in faces]
                for result, interval in (
                    (area, tuple(map(sum, zip(*bounds, strict=True)))),
                    (volume, survey["root_interval"](tetra, 6 * dose**3)),
                ):
                    ends = sorted(diff * x for x in interval)
                    for k in (0, 1):
                        result[k] += ends[k]
            sign = 1 if dose == 48 else -1
            assert min(sign * x for x in (*area, *volume)) > 0
            print(
                arm, dose, "area", survey["fmt"](area), "volume", survey["fmt"](volume)
            )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    main()
