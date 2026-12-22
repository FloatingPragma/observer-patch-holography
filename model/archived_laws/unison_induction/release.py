"""Generate complete releases. Keep each sample and a separate local receipt."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import zipfile

import numpy as np
from ..unison import observer
from ..unison_loom import law as loom
from ..unison_spindle import law as spindle
from .law import KERNEL, collider, settle
from .records import receive, require
from .study import CASES, REMOTE, bookings, measure, summarize


def pack(sample):
    info, tape, book = sample
    buf = BytesIO()
    np.savez(
        buf,
        home=json.dumps(info, sort_keys=True),
        **{"read_" + k: v for k, v in tape.items()},
        **{"book_" + k: v for k, v in book.items()},
    )
    return buf.getvalue()


def restore(blob):
    with np.load(BytesIO(blob), allow_pickle=False) as data:

        def group(prefix):
            return {k[len(prefix) :]: data[k] for k in data if k.startswith(prefix)}

        return json.loads(str(data["home"])), group("read_"), group("book_")


def run_case(level, seed, arm, apparatus, service):
    if arm in ("loom", "spindle"):
        options = {} if arm == "loom" else dict(exchange=spindle.Spindle, hand_stream=638)
        return loom.simulate(level, seed, collider=service, **options)
    return settle(level, seed, arm, service, apparatus)


def release(task):
    root, folder, group, offset, stride = task
    name = f"{group}-{offset}.zip"
    rows = []
    with collider(root) as forward, zipfile.ZipFile(
        folder / name, "x", zipfile.ZIP_DEFLATED
    ) as archive:
        for i, job in enumerate(bookings(group)):
            # Keep each ordinary triple on one worker.
            slot = i // 3 if group == "ordinary" else i
            if slot % stride != offset:
                continue
            raw = pack(run_case(*job, forward))
            if raw != pack(run_case(*job, None)):
                raise ValueError("schedule mismatch")
            archive.writestr(f"{i}.npz", raw)
            sample = restore(raw)
            info, tape, book = sample
            level, seed, arm, apparatus = job
            if group != "ordinary":
                rows.append((i, measure(sample, arm, apparatus)))
                continue
            if arm == "minus":
                d = receive(sample, arm)
                rows.append(
                    (
                        i,
                        dict(
                            level=level,
                            seed=seed,
                            reports=len(d["lab"]),
                            source=int(info["initial_loads"][0] != 1),
                            captures=int((d["hands"] > 0).sum()),
                        ),
                    )
                )
                opening = info["initial_loads"]
            else:
                copies = [observer.delivered(*sample, h, corner_bundle=True) for h in (0, 6)]
                require(
                    copies[0][0] == copies[1][0] and info["initial_loads"] == opening, "control opening"
                )
                if arm == "spindle":
                    ref = info, tape
                else:
                    require(info["records_sha256"] == ref[0]["records_sha256"], "control contacts")
                    for k, v in tape.items():
                        require(np.array_equal(ref[1][k], v), "control field")
    with (folder / name).open("rb") as f:
        pin = sha256(f.read()).hexdigest()
    return group, name, pin, rows


def run(root, folder, full=False, workers=1):
    if workers < 1:
        raise ValueError("positive worker count required")
    folder.mkdir(exist_ok=False, parents=True)
    names = ["example"]
    if full:
        names = (
            ["ordinary", "repeat"]
            + [str(i) for i in range(len(CASES))]
            + [f"remote{i}" for i in range(len(REMOTE))]
        )
    count = min(8, workers) if full else 1
    tasks = [(root, folder, g, i, count) for i in range(count) for g in names]
    rows = {g: [] for g in names}
    pins = {}
    with ProcessPoolExecutor(max_workers=count) as pool:
        for group, name, pin, chunk in pool.map(release, tasks):
            rows[group].extend(chunk)
            pins[name] = pin
    groups = {}
    for group, parts in rows.items():
        groups[group] = [sample for _, sample in sorted(parts)]
    result = summarize(groups)
    data = dict(
        law="Unison Induction",
        status="The final law remains open.",
        kernel=KERNEL,
        numpy=np.__version__,
        releases=pins,
        result=result,
    )
    (folder / "manifest.json").write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf8"
    )
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collider", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    print("Unison Induction. The final law remains open.")
    result = run(args.collider, args.out, args.full, args.workers)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
