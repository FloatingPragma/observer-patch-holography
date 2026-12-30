"""Identify two boundary returns from independently funded W and R standards."""

import gzip
import json
import sys
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
guard = run_path(str(HERE / "guard.py"))
cold = guard["cold"]
labels = "CWMJKLRT"
probes = ("W", "R")
science = ("B", "U", "D")
recipes = dict(cold["single"], W="W", R="R")


def collect(separate):
    api = run_path(str(HERE / "acquire.py"))
    archive = cold["prior"]["r"]["load"](HERE.parents[1] / "books.json.gz")
    result = {}
    for name, bridge in (("separate", None), ("joined", 33360944)):
        mount = api["Mount"](
            True, "pulse", archive, second=("W", 32674377), bridge=bridge
        )
        setup, ready, _ = mount.trial(
            mount.start, "".join(mount.sites), commission=True
        )
        case = {
            "sites": mount.sites,
            "doors": dict(zip(mount.workers, mount.start, strict=True)),
            "priority": mount.roster,
            "setup": setup,
            "shots": {},
        }
        for key in probes + science:
            if name == "separate" and key == "W":
                continue
            limit = 30243 if name == "joined" and key == "D" else 20000
            case["shots"][key], _, _ = mount.trial(
                ready, recipes[key], max_cycles=limit
            )
        if name == "separate":
            for k in ("sites", "doors", "priority", "setup"):
                assert json.loads(json.dumps(case[k])) == separate[k]
            result[name] = case["shots"]
        else:
            result[name] = case
        print("collected", name, flush=True)
    return result


def boundary_reference(shared, previous, now):
    delta = {k: now[k] - previous[k] for k in shared}
    residual = {
        k: 3 * delta[k] - sum(delta[n] for n in neighbours)
        for k, neighbours in shared.items()
    }
    return delta, residual


def fit(shared, previous, now):
    """Only original and new W/R cycle readings on the shared workers enter."""
    changes = {
        ref: boundary_reference(shared, previous[ref], now[ref]) for ref in probes
    }
    anchors = tuple(sorted(k for k in shared if changes["W"][1][k]))
    if len(anchors) != 2:
        raise ValueError("The first standard did not locate two contacts")
    i, j = anchors
    a, b = now["W"][i], now["R"][i]
    c, d = now["W"][j], now["R"][j]
    det = a * d - b * c
    if det == 0:
        raise ValueError("The two standards do not separate the two contact readings")

    def row(v, w):
        # Solve (s,t) [[a,b],[c,d]] = (v,w).
        return {i: (v * d - w * c) / det, j: (a * w - b * v) / det}

    returns = {k: row(changes["W"][1][k], changes["R"][1][k]) for k in anchors}
    correction = {k: row(changes["W"][0][k], changes["R"][0][k]) for k in shared}
    assert set(anchors) == {k for k in shared if changes["R"][1][k]}
    assert returns[i][j] == returns[j][i]
    return anchors, returns, correction


def restore(reading, correction):
    """No source name, funding list, exterior book or original science reading."""
    return {
        k: reading[k] - sum(a * reading[i] for i, a in row.items())
        for k, row in correction.items()
    }


def diagonal(shared, previous, now, columns):
    """One changed W measurement; the separate-branch model uses baseline Green columns."""
    _, residual = boundary_reference(shared, previous, now)
    kappa = {k: v / now[k] for k, v in residual.items() if v}
    return {k: {s: v * columns[s][k] for s, v in kappa.items()} for k in shared}


def decode(case):
    original = {int(k): v for k, v in case["doors"].items()}
    assert case["setup"]["recipe"] == labels + ("A" if "A" in case["sites"] else "") + (
        "E" if "E" in case["sites"] else ""
    ) + ("H" if "H" in case["sites"] else "")
    ready = cold["decode"](case, case["setup"], original, commissioning=True)
    measured = {}
    for key in probes + science:
        shot = case["shots"][key]
        assert shot["recipe"] == recipes[key]
        all_sites = cold["decode"](case, shot, ready)
        measured[key] = {k: all_sites[k] for k in labels}
    return measured


def check(original, separate, original_r, archive):
    assert archive.keys() == {"separate", "joined"}
    baseline = decode(original | {"shots": original["shots"] | {"R": original_r}})
    names = original["sites"]
    shared = {
        k: [n for n, v in names.items() if v in cold["chart"](u)]
        for k, u in names.items()
    }
    # Verify the baseline reference columns using the known interior only.
    # Thus the diagonal test does not need a second changed-mount standard.
    for ref in probes:
        assert all(
            3 * baseline[ref][k] - sum(baseline[ref][n] for n in adjacent)
            == int(k == ref)
            for k, adjacent in shared.items()
        )

    for name in ("separate", "joined"):
        if name == "separate":
            case = separate | {"shots": separate["shots"] | archive["separate"]}
        else:
            case = archive[name]
        outer = {"A": 33360993, "E": 32674377}
        if name == "joined":
            outer["H"] = 33360944
        assert case["sites"] == names | outer
        assert all(
            case["doors"][str(u)] == original["doors"][str(u)] for u in names.values()
        )
        full = case["sites"]
        expected = {"A": {"R"}, "E": {"W"}}
        if name == "joined":
            expected = {"A": {"R", "H"}, "E": {"W", "H"}, "H": {"A", "E"}}
        for k, adjacent in expected.items():
            assert {
                n for n, v in full.items() if v in cold["chart"](full[k])
            } == adjacent
        actual = decode(case)
        refs = {r: actual[r] for r in probes}
        prior = {r: baseline[r] for r in probes}
        anchors, coefficients, correction = fit(shared, prior, refs)
        assert anchors == ("R", "W")
        self_return, cross = (
            (Fraction(1, 3), 0)
            if name == "separate"
            else (Fraction(8, 21), Fraction(1, 21))
        )
        for k in anchors:
            assert coefficients[k] == {
                j: self_return if j == k else cross for j in anchors
            }
        # With unknown separate branches, a single W reference measures the diagonal.
        single = diagonal(shared, prior["W"], refs["W"], prior)
        assert restore(refs["W"], single) == prior["W"]
        assert (restore(refs["R"], single) == prior["R"]) == (name == "separate")
        misses = 0
        for key in science:
            recovered = restore(actual[key], correction)
            assert recovered == baseline[key]
            misses += sum(
                v != baseline[key][k] for k, v in restore(actual[key], single).items()
            )
        assert (misses == 0) == (name == "separate")
        try:
            fit(
                shared,
                dict.fromkeys(probes, prior["W"]),
                dict.fromkeys(probes, refs["W"]),
            )
        except ValueError as error:
            assert "separate" in str(error)
        else:
            raise AssertionError(
                "Two identical W standards cannot identify a two-contact return"
            )
        print(
            name,
            "return matrix diagonal",
            self_return,
            "off-diagonal",
            cross,
            "two standards recover 24/24; diagonal correction misses",
            misses,
            "of 24",
        )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--acquire"]):
        raise SystemExit("Enable assertions. --acquire repeats the new paid shots.")
    read = guard["archive"]
    original = read(HERE / "books.json.gz")["eight"]
    separate = read(HERE / "transfer.json.gz")["RW"]
    original_r = read(HERE / "guard.json.gz")["eight"]["R"]
    path = HERE / "multi.json.gz"
    if sys.argv[1:]:
        raw = json.dumps(
            collect(separate), sort_keys=True, separators=(",", ":")
        ).encode()
        if sys.argv[1:] == ["--record"]:
            with path.open("xb") as stream:
                stream.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
    check(original, separate, original_r, read(path))
