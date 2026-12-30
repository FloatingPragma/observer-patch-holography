"""Forecast first capture and local angles from separate door and range purchases."""

from collections import Counter
from math import acos, degrees, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OPT = run_path(str(HERE.parent / "angle.py"))
LOAD, RAY = OPT["LOAD"], OPT["RAY"]


def lengths(survey, chart):
    local = survey["local"]
    blank = survey["blank"]
    assert not blank
    columns = {}
    loss = {}
    for tag, buyers in survey["columns"].items():
        loss[tag] = sum(RAY["certify_column"](book, chart) for book in buyers.values())
        columns[tag] = {
            h: {site: book.get(site, "") for site in local}
            for h, book in buyers.items()
        }
    s = dict(local=local, blank={h: "" for h in local}, columns=columns)
    return RAY["CAL"](s, survey["members"], chart), loss


def angle_sq(d, v, p, q):
    x, y = d[v, p], d[v, q]
    uu = (x + y - d[p, q]) / 2
    assert uu * uu < x * y
    return degrees(acos(float(uu) / sqrt(float(x * y))))


def predictions(box):
    chart = box["roster"]
    mount = box["trials"]["ring"]
    v = mount["receiver"]
    c = box["ring"][0]
    out = {}
    for arm, s in mount["data"].items():
        d, loss = lengths(s, chart)
        assert s["members"] == [v, *chart[str(v)]["incoming"], c]
        for e0, route in s["paths"].items():
            h = int(e0)
            used = Counter()
            predicted = [h]
            while h != v:
                n, book = s["offers"][str(h)]
                RAY["certify_column"](book, chart)
                issue = bytes.fromhex(book[str(h)])
                assert len(issue) == 1 and issue[0] % 8 < 3
                observed = chart[str(h)]["doors"][issue[0] % 8]
                assert observed is not None
                assert OPT["LAB"]["PARENT"]["M"]["flight"](h, book, chart) == [
                    h,
                    observed,
                ]
                if n == 2:
                    break
                assert n == 1
                k = (issue[0] % 8 + used[h]) % 3
                used[h] += 1
                h = chart[str(h)]["doors"][k]
                assert h not in (c, 25, None) and len(predicted) < 61
                predicted.append(h)
            assert predicted == route
            p = predicted[-2] if h == v else None
            contacts = len(route) - 1
            out[arm, int(e0)] = dict(
                path=predicted,
                door=chart[str(v)]["incoming"].index(p) if p else None,
                elapsed=(contacts // 2) if p else None,
                distances=d,
                loss=loss,
            )
    return out


def compare():
    widths = LOAD(HERE / "preflight.json.gz")
    for w, box in widths.items():
        q = predictions(box)
        v = box["trials"]["ring"]["receiver"]
        c = box["ring"][0]
        for hold, ref, signal in [
            ("occupied", "fill", "on"),
            ("vacant", "off", "drop"),
        ]:
            for n in (96, 192):
                no = q[ref, 8]
                yes = q[signal, 8]
                a = no["path"][-2]
                b = yes["path"][-2]
                theta = []
                for x in (no, yes):
                    d = x["distances"][n]
                    theta.append(
                        (
                            angle_sq(d, v, a, b),
                            angle_sq(d, v, b, c) - angle_sq(d, v, a, c),
                        )
                    )
                print(
                    w,
                    hold,
                    n,
                    "preflight port separation/change in source angle",
                    theta,
                    "edge losses",
                    no["loss"][str(n)],
                    yes["loss"][str(n)],
                )
        if w == "18":
            for arm in ("on", "off", "fill", "drop"):
                for emitter in (8, 97, 15):
                    x = q[arm, emitter]
                    print(
                        arm,
                        emitter,
                        len(x["path"]) - 1,
                        x["path"][-1] % 1000000,
                        x["door"],
                        x["elapsed"],
                    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    compare()
