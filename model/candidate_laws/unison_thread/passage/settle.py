"""Replay each entire booking. Keep the delivered decision window with its receipts."""

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import sys
import subprocess
import numpy as np
from .. import run, law, window

HERE = Path(__file__).parent
ROOT = HERE / "view"
STARTS = [(3, 1553001)] + [(2, 1552000 + i) for i in range(1, 7)]
PHASE = [(3, 1563001)] + [(2, 1562000 + i) for i in range(1, 9)]
END = 22
digest = run.booking.digest


def specification(phase):
    if isinstance(phase, tuple):
        return phase
    if phase:
        return PHASE, HERE / "PHASE_PLAN.md"
    return STARTS, HERE / "PLAN.md"


def pin(phase=False):
    return dict(
        kernel_sha256=run.KERNEL_HASH,
        collider=run.booking.KERNEL,
        plan=digest(specification(phase)[1]),
    )


def generate(repo, root, phase=False):
    starts, _ = specification(phase)
    code = subprocess.check_output(
        ["git", "-C", repo, "show", run.booking.KERNEL + ":" + run.KERNEL_FILE]
    )
    if run.sha256(code).hexdigest() != run.KERNEL_HASH:
        raise ValueError("Collider version")
    root.mkdir(parents=True, exist_ok=False)
    with TemporaryDirectory() as name:
        base = Path(name)
        (base / run.KERNEL_FILE).parent.mkdir(parents=True)
        (base / run.KERNEL_FILE).write_bytes(code)
        (base / "package.json").write_text('{"type":"module"}')
        with ProcessPoolExecutor(max_workers=2) as pool:
            cases = dict(pool.map(run.one, [(base, root, *s) for s in starts]))
    (root / "manifest.json").write_text(
        json.dumps(dict(**pin(phase), numpy=np.__version__, cases=cases), indent=1)
        + "\n"
    )


def cases(root, phase=False):
    starts, _ = specification(phase)
    data = json.loads((root / "manifest.json").read_bytes())
    if any(data[k] != v for k, v in pin(phase).items()) or list(data["cases"]) != [
        f"L{level}-{s}" for level, s in starts
    ]:
        raise ValueError("wrong bookings")
    return data["cases"]


def export(root, dest, phase=False):
    bookings = cases(root, phase)
    dest.mkdir(parents=True, exist_ok=False)
    (dest / "manifest.json").write_bytes((root / "manifest.json").read_bytes())
    for key, row in bookings.items():
        files = root / key
        if row["files"] != {f: digest(files / f) for f in run.booking.FILES}:
            raise ValueError("changed files")
        log = json.loads((files / "home.json").read_bytes())
        with (
            np.load(files / "pass.npz") as meters,
            np.load(files / "versions.npz") as versions,
        ):
            tape, book = dict(meters), dict(versions)
        if (
            key != f"L{log['level']}-{log['seed']}"
            or row["writes"] != log["passes"]
            or row["strict"] != log["strict_repairs"]
        ):
            raise ValueError("wrong run")
        law.audit(log, tape, book)
        packet = {}
        for k, home in enumerate((0, len(log["faces"]) - 1)):
            info, observed, hands, seal = law.deliver(log, tape, book, home)
            if seal != row["seals"][k] or "seed" in info or seal["receiver"] != home:
                raise ValueError("invalid receiver")
            t = min(END, info["passes"])
            header, columns = window.through(info, observed, t)
            current = dict(
                head=np.frombuffer(
                    json.dumps(header, sort_keys=True, separators=(",", ":")).encode(),
                    "u1",
                ),
                **{name: values.copy() for name, values in columns.items()},
                hand=hands[:t].copy(),
            )
            if not k:
                packet = current
            else:
                for name, a in packet.items():
                    np.testing.assert_array_equal(a, current[name], strict=True)
            del info, observed, hands, columns
        del log, tape, book
        np.savez_compressed(dest / (key + ".npz"), **packet)
        print("verified both", key, flush=True)
    hashes = {f.name: digest(f) for f in sorted(dest.iterdir())}
    (dest / "hashes.json").write_text(json.dumps(hashes, indent=1) + "\n")


def read(key, root=ROOT, phase=False):
    hashes = json.loads((root / "hashes.json").read_bytes())
    for name in ("manifest.json", key + ".npz"):
        if digest(root / name) != hashes[name]:
            raise ValueError("unexpected delivery")
    row = cases(root, phase)[key]
    with np.load(root / (key + ".npz")) as data:
        tape = dict(data)
    info = json.loads(tape.pop("head").tobytes())
    if "seed" in info or info["passes"] != min(row["writes"], END):
        raise ValueError("wrong prefix")
    hand = tape.pop("hand")
    return info, tape, hand


if __name__ == "__main__":
    if sys.argv[1] in ("run", "phase-run"):
        generate(Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[1] == "phase-run")
    elif sys.argv[1] in ("export", "phase-export"):
        export(Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[1] == "phase-export")
    else:
        raise ValueError("run or export")
