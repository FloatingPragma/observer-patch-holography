"""Rerun complete repairs with independent hand draws on the frozen experiment."""

from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from math import log
from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch
import json
import sys

import numpy as np
from scipy.stats import binomtest, fisher_exact
from ...unison_shuttle import law as shuttle
from ...unison_spindle import law as spindle
from .. import law, run
from . import phase, prepare, read

HERE = prepare.HERE
BOOK = {
    f"{a}-{i:03d}": (a, j, i)
    for a, j in [("pp", 15821), ("pm", 15822)]
    for i in range(1, 193)
}


def simulate(setting, kernel=None, magnitudes=None):
    seed, arm, j, i, _, _ = setting
    used = []

    def initialize(head, flag, source):
        if used or not isinstance(source, np.random.Generator):
            raise ValueError("unexpected instrument")
        used.append(True)
        return spindle.Spindle(head, flag, np.random.default_rng([seed, 638, j, i]))

    with patch.object(
        shuttle, "spindle", SimpleNamespace(Spindle=initialize, HERE=spindle.HERE)
    ):
        sample = prepare.execute(seed, arm, kernel, magnitudes)
    if not used:
        raise ValueError("no hand source")
    return sample


def repeat(job):
    kernel, root, key, setting = job
    seed, arm, _, _, site, label = setting
    sample = simulate(setting, kernel)
    prepare.check_replay(sample, simulate(setting))
    pinned = read.ROOT / f"{seed}-{arm}"
    log, tape, book = sample
    if log != json.loads((pinned / "home.json").read_bytes()):
        raise ValueError("changed contact history")
    with np.load(pinned / "pass.npz") as orig:
        if set(orig.files) != set(tape):
            raise ValueError("different schema")
        for column, value in tape.items():
            np.testing.assert_array_equal(value, orig[column], strict=True)
    seals = run.check_copies(*sample)
    origin, meter, hands, seal = law.deliver(*sample, site)
    if seal["receiver"] != site or "seed" in origin:
        raise ValueError("unverified delivery")
    answer = int(hands[label - 1, site])
    if (
        abs(answer) != 1
        or origin["passes"] != log["passes"]
        or seal["active_sha256"] != seals[0]["active_sha256"]
    ):
        raise ValueError("missing release")
    # Non-hand files are byte equivalent after decoding. Preserve each new
    # version archive and identify its exact shared files in the manifest.
    path = root / (key + ".npz")
    np.savez_compressed(path, **book)
    return key, dict(
        file=prepare.digest(path),
        sign=answer,
        end=[x["seal"] for x in [seals[0], seal, seals[1]]],
        active=seal["active_sha256"],
        local=[x["local_sha256"] for x in [seals[0], seal, seals[1]]],
    )


def receipt():
    return dict(
        **prepare.pin(),
        settings=prepare.digest(read.ROOT / "manifest.json"),
        selection=prepare.digest(HERE / "REPEAT_PLAN.md"),
        locked=prepare.digest(HERE / "phase.json"),
    )


def generate(repo, root, treatments=None, meta=None, task=repeat):
    if treatments is None:
        treatments = {
            k: (phase.SEED, *x, phase.SITE, phase.LABEL) for k, x in BOOK.items()
        }
        meta = receipt()
    code = check_output(
        ["git", "-C", repo, "show", run.booking.KERNEL + ":" + run.KERNEL_FILE]
    )
    if sha256(code).hexdigest() != run.KERNEL_HASH:
        raise ValueError("Collider identity")

    root.mkdir(parents=True, exist_ok=False)
    with TemporaryDirectory() as tmp:
        base = Path(tmp)
        (base / run.KERNEL_FILE).parent.mkdir(parents=True)
        (base / run.KERNEL_FILE).write_bytes(code)
        (base / "package.json").write_text('{"type":"module"}')
        with ProcessPoolExecutor(max_workers=4) as pool:
            cases = dict(
                pool.map(
                    task,
                    [(base, root, k, setting) for k, setting in treatments.items()],
                )
            )
    (root / "manifest.json").write_text(
        json.dumps(dict(**meta, cases=cases), indent=1) + "\n"
    )


def audit(path, raw=None):
    meta = json.loads(path.read_bytes())
    if any(meta[k] != v for k, v in receipt().items()) or list(meta["cases"]) != list(
        BOOK
    ):
        raise ValueError("different protocol")
    cases = meta["cases"]
    if len(set(item["active"] for item in cases.values())) != len(cases):
        raise ValueError("duplicate receipts")
    for key, r in cases.items():
        arm = BOOK[key][0]
        if raw is not None:
            base = read.ROOT / f"{phase.SEED}-{arm}"
            src = raw / (key + ".npz")
            if prepare.digest(src) != r["file"]:
                raise ValueError("corrupt answers")
            with np.load(src) as a, np.load(base / "pass.npz") as b:
                sample = json.loads((base / "home.json").read_bytes()), dict(b), dict(a)
            law.audit(*sample)
            for j, h in enumerate((0, 11, 79)):
                _, _, signs, seal = law.deliver(*sample, h)
                if (
                    seal["seal"],
                    seal["active_sha256"],
                    seal["local_sha256"],
                    signs[6, 11],
                ) != (r["end"][j], r["active"], r["local"][j], r["sign"]):
                    raise ValueError("different answers")
    return cases


def score(path=HERE / "repeats.json", raw=None):
    cases = audit(path, raw)
    frozen = json.loads((HERE / "phase.json").read_bytes())
    np.testing.assert_allclose(
        frozen["positive"], phase.report()["positive"], atol=1e-9, rtol=0
    )
    table = []
    result = {}
    for arm, p, q in zip(
        ("pp", "pm"), frozen["positive"], frozen["positive"][::-1], strict=True
    ):
        y = [r["sign"] for k, r in cases.items() if BOOK[k][0] == arm]
        if len(y) != 192 or not set(y).issubset({-1, 1}):
            raise ValueError("missing sign")
        a, b = y.count(1), y.count(-1)
        table.append([a, b])
        value = a * log((p - read.PAD) / (q + read.PAD)) + b * log(
            (1 - p - read.PAD) / (1 - q + read.PAD)
        )
        tail = float(binomtest(a, len(y), p).pvalue)
        result[arm] = dict(
            plus=a,
            n=len(y),
            expected=len(y) * p,
            log_ratio=value,
            tail=tail,
            above=value > log(400),
            flag=tail <= 0.0025,
        )
    return dict(
        source=prepare.digest(path),
        arms=result,
        equal=float(fisher_exact(table).pvalue),
    )


if __name__ == "__main__":
    if len(sys.argv) == 4 and sys.argv[1] == "run":
        generate(Path(sys.argv[2]), Path(sys.argv[3]))
    else:
        raw = Path(sys.argv[1]) if len(sys.argv) > 1 else None
        print(json.dumps(score(raw=raw), indent=1))
