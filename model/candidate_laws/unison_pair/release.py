"""Generate, reopen and check every full pair experiment."""

import argparse
from hashlib import sha256
from pathlib import Path
import json
import numpy as np
from ..chime import sphere
from ..unison import observer
from ..unison_loom.circuit_work.release import PIN, collider, compare, load, save
from .experiment import Bench, route, settle
from .guide import OffsetGuide, Blind, Stored, Distant, path_for
from .clocks import lists, score
from .weigh import forecast, mask, validate, substitutions
from .read import analyze
from .independent import predict
from .tickets import require

# The registered labels below also identify the original local manifest bytes.
PANELS = {
    "archive": (Bench, "Unison pair memory with {}"),
    "offset_run": (OffsetGuide, "Unison pair memory on a guide with offset watches with {}"),
    "weighing": (Blind, "Unison pair memory on a guide with local enrollment with {}"),
    "saved": (Stored, "Unison pair memory with stored enrollment at 0 on {}"),
    "distant": (Distant, "Unison pair memory with stored enrollment at 208 on {}"),
}


def orders(kind):
    return [9093, 6093, 7093, 8093] if kind is Bench else [6093]


def homes(kind, book):
    if kind is Bench:
        path = route(book["neighbors"])
        return [0, path[6], path[15], 319]
    return path_for(book["neighbors"], kind.anchor) + [319]


def encode(obj):
    return json.dumps(obj, indent=2, allow_nan=False) + "\n"


def generate(root, ld):
    root.mkdir(exist_ok=False)
    with collider(ld) as server:
        for folder, (kind, label) in PANELS.items():
            for name in ("spindle", "loom"):
                dest = root / folder / name
                dest.mkdir(parents=True)
                rows = []
                for seed in orders(kind):
                    sample = settle(name, seed, server, equip=kind)
                    compare(sample, settle(name, seed, equip=kind), hands=True)
                    files = save(sample, dest / str(seed))
                    archived = load(dest / str(seed))
                    compare(sample, archived, hands=True)
                    receipts = [
                        observer.delivered(*archived, who=person, corner_bundle=True)[3]
                        for person in homes(kind, sample[0])
                    ]
                    require(len({x["active_sha256"] for x in receipts}) == 1, "agreement")
                    rows.append(dict(seed=seed, files=files, receipts=receipts))
                    print(name, folder, seed, flush=True)
                data = dict(law=label.format(name), kernel=PIN, numpy=np.__version__, releases=rows)
                (dest / "manifest.json").write_text(encode(data), encoding="utf-8", newline="\n")


def apparatus(kind, info, tape, rest):
    lab = tape["lab"]
    if kind is Bench:
        forecast_lab, defects = predict(info)
        np.testing.assert_array_equal(lab, forecast_lab)
        answer = analyze(lab)
        return dict(violations=defects, measured=answer)
    saved = lists(lab)
    if kind is OffsetGuide:
        return score(saved, rest)
    path = homes(kind, info)[:3]
    roles = dict(zip(path, [0, 3, 1], strict=True))
    saved = {k: [(roles.get(h, -1 - h), s, x) for h, s, x in rows] for k, rows in saved.items()}
    forecasts = forecast(mask(saved))
    validate(saved, forecasts)
    rejected = substitutions(saved, forecasts)
    # This independent preparation check runs only after all withheld tests.
    words = sphere._codes(info).reshape(len(info["faces"]), -1, 3)
    for i, x in enumerate(forecasts):
        w = words[path[-1 if i >= 20 else 0], (0 if kind.early else 15) + i % 20]
        n = sum(int(u % 3 == u // 3 % 3) for u in w)
        require((x[4] if x else 0) == 4 * n, "preparation")
    return dict(path=path, answers=forecasts, rejected=rejected)


def audit(root):
    summary = {}
    rest = {}
    for folder, (kind, label) in PANELS.items():
        control = {}
        for name in ("spindle", "loom"):
            dest = root / folder / name
            raw = (dest / "manifest.json").read_bytes()
            data = json.loads(raw)
            require(data["kernel"] == PIN and data["law"] == label.format(name), "identity")
            rows = data["releases"]
            require([r["seed"] for r in rows] == orders(kind), "bookings")
            results = []
            for row in rows:
                path = dest / str(row["seed"])
                require(
                    row["files"]
                    == {p.name: sha256(p.read_bytes()).hexdigest() for p in path.iterdir()},
                    "file change",
                )
                sample = load(path)
                check = homes(kind, sample[0])
                require([r["receiver"] for r in row["receipts"]] == check, "homes")
                info, tape, _, receipt = observer.delivered(*sample, who=319, corner_bundle=True)
                require(
                    receipt == row["receipts"][-1]
                    and all(
                        x["active_sha256"] == receipt["active_sha256"] for x in row["receipts"]
                    ),
                    "receipt",
                )
                digest = sha256(tape["lab"].tobytes()).hexdigest()
                require(control.setdefault(row["seed"], digest) == digest, "control")
                answer = apparatus(kind, info, tape, rest.get(name))
                if kind is Bench:
                    e = sum(answer["measured"]["material"]["rest"]["pulses"])
                    require(rest.setdefault(name, e) == e, "calibration")
                results.append(dict(seed=row["seed"], lab=digest, reading=answer))
                print(name, folder, row["seed"], digest, flush=True)
            summary[folder + "/" + name] = dict(source=sha256(raw).hexdigest(), releases=results)
    return summary


if __name__ == "__main__":
    print("Unison Pair on Spindle and Loom. The final law remains open.")
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    parser.add_argument("--collider", type=Path)
    args = parser.parse_args()
    if args.collider:
        generate(args.root, args.collider)
    result = audit(args.root)
    (args.root / "readings.json").write_text(encode(result), encoding="utf8", newline="\n")
