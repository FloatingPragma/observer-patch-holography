"""Read cap energy first. Only afterward compare to published clock ratios."""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import sys

for key in (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "MKL_NUM_THREADS",
):
    os.environ[key] = "1"

import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[2] / "runs"
LDC = HERE.parents[6] / "large-defect-collider/science/sphere_vacuum"
OUT = HERE / "receipt.json"
SHARES = (0.2, 0.3, 0.4, 0.5, 0.6, 0.7)
RELEASE = "20261203-electric-seams-v1"
PIN = "3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135"
MOUNT = (
    Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam")
    / RELEASE
    / "observations/level3"
)


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def wire(archive):
    index = RUNS / "manifest.json"
    assert (
        sha(index) == "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a"
    )
    table = json.loads(index.read_bytes())
    line = table["runs"][2]
    file = RUNS / line["archive"]
    assert table["release"] == RELEASE and sha(file) == line["archive_sha256"]
    assert line["level"] == 3 and line["seed"] == 2026120113
    if archive:
        assert sha(archive / "manifest.json") == PIN
        assert sha(archive / file.name) == sha(file)
    with np.load(file) as z:
        graph, back, rows = (
            z[name] for name in ("neighbors", "reverse", "primary_rows")
        )
        offered = (rows[:, 7, None] >> np.arange(3)) & 1
        active = offered & offered[graph, back]
        assert np.array_equal(active, (rows[:, 4:7] >> 4) != 3)
        return dict(
            owners=len(graph),
            seed=str(line["seed"]),
            level=3,
            enrolled=active,
            peers=graph,
            back=back,
        ), sha(file)


def disk(area, polar, c):
    """Measured cap area and angular order. No whole-sphere area or rim angle."""
    # Match a shell of equal polar angle to a flat annulus of the same area.
    # r^2 has constant density in that annulus, so use its exact midpoint.
    order = np.argsort(polar)
    starts = np.r_[0, 1 + np.where(np.diff(polar[order]) > 1e-8)[0]]
    layer = np.add.reduceat(area[order], starts)
    middle = np.cumsum(layer) - layer / 2
    radial = np.empty(len(order))
    radial[order] = np.repeat(middle, np.diff(np.r_[starts, len(order)]))
    radius = np.sqrt(area.sum() / np.pi)
    return (radius**2 - radial / np.pi) / (2 * c * radius)


def angular_disk(theta, edge, radius, c):
    """Flat disk under the continuous equal-area map, including the same rim."""
    rim = 2 * radius * np.sin(edge / 2)
    radial = 2 * radius * np.sin(theta / 2)
    return (rim**2 - radial**2) / (2 * c * rim)


def calibrate(time, energy, modular):
    return float(2 * np.pi * np.dot(time, energy) / modular)


def sample(caps, model, place, target, c, alternate):
    cap = caps.Cap(model, place["centre"], 2 * np.arcsin(np.sqrt(target)))
    area = model.area[cap.faces]
    polar = cap.polar
    # Same tapered, neutral flux dipole as readings.cap_clock.
    side = np.cross(place["centre"], place["tangent"])
    envelope = (
        np.exp(-0.5 * (polar / (0.4 * cap.edge)) ** 2)
        * np.maximum(0, 1 - (polar / cap.edge) ** 2) ** 2
    )
    weight = area * envelope
    cue = model.dirs[cap.faces] @ side
    push = weight * (cue - np.dot(weight, cue) / weight.sum())
    assert abs(push.sum()) < 1e-10
    reduction = cap.reduce()
    measured = reduction.kick_p(push)
    energy = push**2 / (2 * area)
    times = disk(area, polar, c)
    tau = angular_disk(polar, cap.edge, model.r_geo, c)
    assert np.min(times) > 0 and np.all(energy[tau <= 0] == 0)
    modular = measured["S"]
    # A separately resolved temperature bracket retains even the dim modes.
    u = envelope * cue
    u = u - u.mean()
    temp = reduction.temperature_p(u)
    bottom = temp["T"] - temp["unresolved_part"]
    top = bottom + temp["unresolved_bound"]
    inverse = (area * (u * u) / times).sum() / (2 * np.pi)
    return dict(
        centre=place["name"],
        nominal=target,
        faces=len(area),
        share=cap.share,
        area=float(area.sum()),
        rim=float(cap.edge),
        energy=float(energy.sum()),
        modular=modular,
        unresolved=measured["unresolved_share"],
        accepted=bool(measured["unresolved_share"] < caps.SHARE_MAX),
        flat_energy=float(np.dot(times, energy)),
        angle_energy=float(np.dot(tau, energy)),
        counted=calibrate(times, energy, modular),
        angular=calibrate(tau, energy, modular),
        alternate=calibrate(disk(area, polar, alternate), energy, modular),
        temperature=[float(bottom / inverse), float(top / inverse)],
    )


def acquire(ldc, archive):
    """The three models' inputs contain no saved ratio or predicted lapse."""
    wiring, source_hash = wire(archive)
    sys.path.insert(0, str(ldc))
    import caps
    import chart
    import control
    import screen
    import vacuum

    sys.path.pop(0)
    modules = [caps, chart, control, screen, vacuum]
    assert all(Path(m.__file__).resolve().parent == ldc.resolve() for m in modules)
    charts = {}
    for label in ("L3_registered", "L3_full", "conformal"):
        if label == "conformal":
            model = control.round_sphere(3)
            centres = control.centres(model)
            speed = alt = 1.0
        else:
            mesh = chart.build(wiring, full=label == "L3_full")
            assert mesh.checks()["ok"]
            model = screen.screen_model(mesh)
            centres = screen.centres(model)
            speed = model.light["c_light"]
            alt = vacuum.C_LATTICE
        rows = [sample(caps, model, p, s, speed, alt) for p in centres for s in SHARES]
        charts[label] = dict(
            speed=speed, regular_speed=alt, area=float(model.area.sum()), rows=rows
        )
    return dict(
        release=RELEASE,
        run_manifest_sha256=PIN,
        archive_sha256=source_hash,
        instruments={m.__name__: sha(Path(m.__file__)) for m in modules},
        charts=charts,
    )


def summarize(rows):
    live = [r for r in rows if r["accepted"]]
    assert live

    def limits(vals):
        return [float(min(vals)), float(max(vals))]

    out = dict(reached=len(rows), resolved=len(live))
    for k in ["counted", "angular", "alternate"]:
        q = np.array([r[k] for r in live])
        s = np.array([r["share"] for r in live])
        out[k] = dict(
            q=limits(q),
            coefficient=limits((1 - q**2) / s),
            rms_to_unit=float(np.sqrt(np.mean((q - 1) ** 2))),
            rms_to_share=float(np.sqrt(np.mean((q - np.sqrt(1 - s)) ** 2))),
        )
    return out


def compare(data, ldc):
    """Only this second phase accesses the LDC comparison output."""
    ref = ldc / "results.json"
    assert (
        sha(ref) == "88b3b6be2f45da9d47ba1da32ea463b58842c6e25660767b83036ea71508b6d4"
    )
    old = json.loads(ref.read_bytes())
    for name, bank in data["charts"].items():
        c = (
            old["control"]["conformal"]["mesh_3"]
            if name == "conformal"
            else old["charts"][name]
        )
        table = c["clock"]
        diffs = []
        for row, vector in zip(bank["rows"], table["rows"], strict=True):
            t = dict(zip(table["columns"], vector, strict=True))
            assert t["centre"] == row["centre"] and t["share_nominal"] == row["nominal"]
            assert t["faces"] == row["faces"] and t["resolved"] == row["accepted"]
            assert abs(t["share"] - row["share"]) < 1e-8
            if row["accepted"]:
                diffs.append(abs(t["q_sky"] - row["angular"]))
        assert max(diffs) < 1e-5
        bank["summary"] = summarize(bank["rows"])
    data["comparison_sha256"] = sha(ref)
    return data


def normalize(x):
    if isinstance(x, dict):
        return {k: normalize(v) for k, v in x.items()}
    if isinstance(x, list):
        return [normalize(v) for v in x]
    if isinstance(x, float):
        return float(f"{x:.10g}")
    return x


def verify(data):
    saved = json.loads(OUT.read_bytes())
    assert data.keys() == saved.keys()
    for key in data:
        if key != "charts":
            assert data[key] == saved[key]
    assert saved["charts"].keys() == data["charts"].keys()
    for name, c in data["charts"].items():
        prior = saved["charts"][name]
        for key in ("area", "speed", "regular_speed"):
            assert abs(c[key] - prior[key]) < 1e-7
        for key, item in c["summary"].items():
            if isinstance(item, dict):
                for k, v in item.items():
                    assert np.allclose(
                        v, prior["summary"][key][k], rtol=1e-5, atol=1e-8
                    )
            else:
                assert item == prior["summary"][key]
        for r, s in zip(c["rows"], prior["rows"], strict=True):
            assert (s["unresolved"] < 0.001) == s["accepted"]
            for k, v in r.items():
                if k in ("centre", "nominal", "faces", "accepted"):
                    assert v == s[k]
                elif k != "unresolved" and (
                    r["accepted"]
                    or k not in ("modular", "counted", "angular", "alternate")
                ):
                    assert np.allclose(v, s[k], rtol=1e-5, atol=1e-8), (
                        name,
                        k,
                        v,
                        s[k],
                    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--ldc", type=Path, default=LDC)
    p.add_argument("--archive", type=Path)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions")
    output = normalize(compare(acquire(args.ldc, args.archive), args.ldc))
    if args.write:
        assert args.archive
        with OUT.open("x") as f:
            f.write(json.dumps(output, indent=2) + "\n")
    else:
        verify(output)
    print(json.dumps({k: b["summary"] for k, b in output["charts"].items()}, indent=2))
