"""Compare the signed purchases and the actual optical receiving event."""

from fractions import Fraction as Q
from math import acos, degrees, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RADAR = run_path(str(HERE / "read.py"))
RANGES = run_path(str(HERE.parents[2] / "observer_clock/ranges/read.py"))
calibrate = RANGES["ANGLE"]["RAY"]["CAL"]
load = RADAR["load"]


def collect(gate):
    base = load(HERE.parent / "books.json.gz")
    output = {}
    for width in (14, 18):
        chart = base[str(width)]["roster"]
        ref = base[str(width)]["trials"]
        signals = load(HERE / f"{width}-both-{gate}.json.gz")
        for dose in (96, 192):
            label = "early" if gate == 1 else "ranges"
            rows = load(HERE / f"{label}-{width}-{dose}.json.gz")
            assert rows.keys() == signals.keys()
            for key, panel in rows.items():
                g, h, program, trial = key.split("/")
                old = ref[g][h]["runs"][program + "/" + trial]
                y, f, o = panel["members"]
                words = bytes.fromhex(old["prior"][str(o)] + signals[key][str(o)])
                # At O the receive cut includes the rest of the native receiving
                # visit. No later local issue may intervene before the survey.
                cred, debt = panel["cut"][str(o)]
                end = cred + debt
                assert panel["local"][str(o)][1:] == [cred, debt]
                assert (
                    end <= len(words) and sum(x % 8 >= 3 for x in words[:end]) == cred
                )
                opening = len(bytes.fromhex(old["prior"][str(o)]))
                landed = next(
                    i
                    for i in range(opening, len(words))
                    if words[i] % 8 >= 3
                    and words[i] & 128
                    and chart[str(o)]["incoming"][words[i] % 8 - 3] == y
                )
                assert landed < end and all(x % 8 >= 3 for x in words[landed:end])
                ds = calibrate(
                    dict(
                        local=panel["local"],
                        blank=panel["zero"],
                        columns={str(dose): panel["columns"]},
                    ),
                    panel["members"],
                    chart,
                )[dose]
                r2 = ds[y, o]
                dot = (r2 + ds[y, f] - ds[o, f]) / 2
                assert 0 < dot * dot < r2 * ds[y, f] and dot > 0
                cos2 = dot * dot / (r2 * ds[y, f])
                output[width, dose, key] = (r2, cos2)
            col = [v[0] for k, v in output.items() if k[:2] == (width, dose)]
            ang = [
                degrees(acos(sqrt(v[1])))
                for k, v in output.items()
                if k[:2] == (width, dose)
            ]
            print(
                gate,
                width,
                dose,
                "squared Y–O range extrema",
                min(col),
                max(col),
                "angular extrema",
                round(min(ang), 3),
                round(max(ang), 3),
            )
    for width in (14, 18):
        for dose in (96, 192):
            a, b = [output[width, dose, f"ring/{occ}/222/long"] for occ in (0, 1)]
            print(
                "Matched source change",
                width,
                dose,
                "from",
                a[0],
                "to",
                b[0],
                "Y port separation",
                round(degrees(acos(sqrt(b[1]))), 3),
            )
    return output


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    early = collect(1)
    late = collect(39)
    for width in (14, 18):
        for dose in (96, 192):
            e0 = early[width, dose, "ring/0/222/long"][0]
            e1 = early[width, dose, "ring/1/222/long"][0]
            l1 = late[width, dose, "ring/1/222/long"][0]
            bound = sqrt(e0) + (31 * sqrt(e1) + 7 * sqrt(l1)) / 38
            assert all(x > Q(16, 25) for x in (e0, e1, l1))
            print(
                width,
                dose,
                "speed must exceed",
                round(bound, 6),
                "from squared ranges",
                e0,
                e1,
                l1,
            )
    assert all(0 < v[0] < 1 for tab in (early, late) for v in tab.values())
    assert (
        late[14, 96, "ring/0/222/long"][0]
        == late[14, 96, "ring/1/222/long"][0]
        == Q(2, 3)
    )
    assert (
        late[14, 192, "ring/0/222/long"][0]
        == late[14, 192, "ring/1/222/long"][0]
        == Q(383, 576)
    )
    assert all(
        tab[14, 192, f"ring/{state}/222/long"][0] == Q(383, 576)
        for tab in (early, late)
        for state in (0, 1)
    )
    print(
        "One work unit per K period misses the transferable clock bound; two fits the signed times and purchases at both gates."
    )
