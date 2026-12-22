"""Recompute the hidden wait receipt from authenticated deliveries."""

import argparse
import json
import math
from pathlib import Path
from statistics import mean, median

import numpy as np

from ....observer import sphere
from .... import observer, versions
from ... import law, receive
from .. import campaign, quiet
from ..verify import digest
from . import archive, clock, local_clock as reader, response, windows

HERE = Path(__file__).parent
KERNEL = "1510d6f5e11f963990f80451bf813f30eab4ccac"
FRESH = range(731001, 731017)


def read(path):
    return json.loads(path.read_bytes())


def validate(level, seed, raw, log, tape, receipts):
    faces = log["faces"]
    if (raw["seed"] != seed or raw["level"] != level or log["level"] != level
            or faces != sphere.sphere(level).tolist() or raw["faces"] != faces
            or set(faces[0]) & set(faces[-1])
            or {0, 2}.issubset(log["final_loads"])
            or raw["final_loads"] != log["final_loads"]
            or raw["passes"] != log["passes"] or log["passes"] != len(tape["rate"])
            or np.any(tape["rate"][:, :, 3])
            or receipts["first"]["active_sha256"] != receipts["last"]["active_sha256"]
            or [receipts[k]["receiver"] for k in ("first", "last")] != [0, len(faces)-1]):
        raise ValueError("invalid booking, chart, settlement or delivery")


def load(root, level, seed, original, ref=None):
    key = f"L{level}-{seed}"
    folder = root / "unforced" / key if original else root / key
    raw = read(folder / "home.json")
    if original:
        faces, tape, flux, _, source = archive.reports(root, level, seed)
        receipts = read(folder / "manifest.json")["receipts"]
        validate(level, seed, raw, raw, tape, receipts)
    else:
        log, tape, receipts = receive.both(seed, folder=folder)
        validate(level, seed, raw, log, tape, receipts)
        if receipts != read(folder / "receipts.json"):
            raise ValueError("Collider receipt mismatch")
        flux = receive.loads(log, tape)
        faces = log["faces"]
        source = dict(run=key, writes=log["passes"], active=receipts["first"]["active_sha256"],
                      files={name: digest(folder/name)["sha256"] for name in
                             ("home.json", "pass.npz", "versions.npz", "receipts.json")})
    if ref and any(source[k] != ref[k] for k in ("run", "active", "writes")):
        raise ValueError("historical mismatch")
    return faces, tape, flux, dict(source, receipts=receipts)


def experiment(root, level, original=False, fresh=None):
    reference, = [r for r in read(HERE/"windows.json")["levels"] if r["level"] == level]
    seeds = [s for l, s in campaign.RUNS if l == level]
    faces, tape, flux, calibration = load(root, level, seeds[0], original, reference["calibration"])
    baseline = response.fit(faces, tape, flux)
    models = []
    for h in (0, len(faces)-1):
        data = reader.extract(faces, tape, h)
        models.append((reader.train(data), reader.train(data, terminal=True),
                       reader.train(data, independent=True)))
    del tape, flux
    records = []
    bookings = zip(seeds[1:], reference["tests"], strict=True)
    if fresh is not None:
        bookings = ((s, None) for s in FRESH)
        root = fresh
    for seed, ref in bookings:
        faces, tape, flux, source = load(root, level, seed, original, ref)
        n = max(0, source["writes"]-32)
        refs = {b["home"]: b for b in ref["banks"] if b["radius"] == 0} if ref else {}
        if ref and (ref["starts"] != n or set(refs) != {0, len(faces)-1}):
            raise ValueError("historical denominator")
        rows = reader.evaluate(models, baseline, faces, tape, refs) if n else []
        records.append(dict(source, starts=n, rotation_identity=n == 1, rows=rows))
        del tape, flux
    eligible = [r for r in records if r["starts"]]
    return dict(level=level, calibration=calibration, records=records,
                short=len(records)-len(eligible), eligible=len(eligible),
                summary=[summarize([r["rows"][i] for r in eligible], i, fresh is not None)
                         for i in range(2)])


def verdict(rows, index):
    if len(rows) < 8:
        return {"long" if index else "primary": "inconclusive",
                **({} if index else {"pair": "inconclusive"})}

    def passed(key):
        values = [r["effects"][key] for r in rows]
        enough = mean(values) >= .02 if key == "delta" and not index else mean(values) > 0
        return enough and 4*sum(v > 0 for v in values) >= 3*len(values)

    def label(ok):
        return "support" if ok else "reject"

    if index:
        return dict(long=label(passed("delta")))
    return dict(primary=label(passed("delta")), pair=label(passed("better") and passed("broken")))


def summarize(rows, index, prospective):
    result = {}
    if prospective:
        result["decision"] = verdict(rows, index)
    if not rows:
        return result
    for key in rows[0]["effects"]:
        values = [r["effects"][key] for r in rows]
        result[key] = dict(mean=mean(values), median=median(values),
                           wins=sum(v > 0 for v in values),
                           omit=[mean(values[:i]+values[i+1:]) for i in range(len(values))]
                           if len(values) > 1 else [])
    result["pooled"] = dict(total=sum(r["paired"]["total"] for r in rows),
                            local=[sum(r["local"][i]["exact"] for r in rows) for i in range(2)],
                            pair=sum(r["paired"]["exact"] for r in rows),
                            broken=sum(r["broken"] for r in rows),
                            **{k: sum(sum(r["controls"][k]) for r in rows)
                               for k in rows[0]["controls"]})
    return result


def compare(actual, expected):
    if type(actual) is not type(expected):
        raise ValueError("type changed")
    if isinstance(actual, dict):
        if actual.keys() != expected.keys():
            raise ValueError("fields changed")
        for key in actual:
            compare(actual[key], expected[key])
    elif isinstance(actual, list):
        for a, b in zip(actual, expected, strict=True):
            compare(a, b)
    elif isinstance(actual, float):
        if not math.isfinite(actual) or not math.isclose(actual, expected, abs_tol=1e-8, rel_tol=1e-10):
            raise ValueError("numerical drift")
    elif actual != expected:
        raise ValueError("record changed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--archive", type=Path)
    source.add_argument("--known", type=Path)
    parser.add_argument("--fresh", type=Path)
    parser.add_argument("--levels", nargs="+", type=int, choices=[2, 3, 4], default=[3])
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", type=Path)
    mode.add_argument("--check", type=Path)
    args = parser.parse_args()
    if args.fresh and (args.archive or args.levels != [3]):
        parser.error("fresh requires Collider Level 3")
    if args.write and args.write.exists():
        raise FileExistsError(args.write)
    modules = [observer, versions, receive, law, campaign, quiet, archive, response, windows,
               clock, reader, sphere, observer.memory]
    result = dict(version=1, law="Unison Arc", ridge=reader.RIDGE, waits=[1, 32], long=[9, 32],
                  releases=[archive.PULSE, archive.QUIET], collider=KERNEL if args.known else None,
                  source="archive" if args.archive else ("fresh" if args.fresh else "replay"),
                  evaluator=digest(Path(__file__))["sha256"],
                  sources={m.__name__: digest(Path(m.__file__))["sha256"] for m in modules},
                  panels=[experiment(args.archive or args.known, level, bool(args.archive), args.fresh)
                          for level in args.levels])
    if args.check:
        compare(result, read(args.check))
    else:
        with args.write.open("x") as stream:
            json.dump(result, stream, allow_nan=False, separators=(",", ":"))
            stream.write("\n")


if __name__ == "__main__":
    main()
