"""Replay and check separately sealed field preparations."""

from hashlib import sha256
import json
import numpy as np
from ..unison import observer
from ..unison_tally.meters import require
from ..unison_loom.circuit_work.release import collider, compare, save, load, PIN


def two(sample):
    return [
        observer.delivered(*sample, who=h, corner_bundle=True)[-1]
        for h in (0, len(sample[0]["faces"]) - 1)
    ]


def label(item):
    return "L{level}-{seed}".format(**item) + (
        "_" + item["arm"] if "arm" in item else ""
    )


def release(root, ld, law, settings, trial):
    root.mkdir()
    with collider(ld) as server:
        for name in ("spindle", "loom"):
            dest = root / name
            dest.mkdir()
            manifest = dict(
                law=law, hand=name, kernel=PIN, numpy=np.__version__, releases=[]
            )
            for item in settings:
                sample = trial(name, **item, service=server)
                other = trial(name, **item, reverse=True)
                compare(sample, other, hands=True)
                folder = dest / label(item)
                files = save(sample, folder)
                reread = load(folder)
                compare(sample, reread, hands=True)
                receivers = two(reread)
                require(two(other) == receivers, "replay receipt")
                print(name, folder.name, sample[0]["passes"], flush=True)
                manifest["releases"].append(
                    dict(**item, files=files, receivers=receivers)
                )
            p = dest / "manifest.json"
            p.write_text(
                json.dumps(manifest, indent=2) + "\n", encoding="utf-8", newline="\n"
            )
            print(name, sha256(p.read_bytes()).hexdigest(), flush=True)


def delivered(root, law, settings, read):
    for name in ("spindle", "loom"):
        d = root / name
        r = json.loads((d / "manifest.json").read_bytes())
        require(r["hand"] == name and r["kernel"] == PIN and r["law"] == law, "law")
        for spec, item in zip(settings, r["releases"], strict=True):
            require(all(item[k] == v for k, v in spec.items()), "booking")
            key = label(spec)
            folder = d / key
            for file in ("home.json", "pass.npz", "versions.npz"):
                require(
                    sha256((folder / file).read_bytes()).hexdigest()
                    == item["files"][file],
                    "release",
                )
            sample = load(folder)
            require(sample[0]["seed"] == spec["seed"], "seed")
            seen = []
            for h, receipt in zip(
                (0, 20 * 4 ** spec["level"] - 1), item["receivers"], strict=True
            ):
                info, tape, _, stamp = observer.delivered(
                    *sample, who=h, corner_bundle=True
                )
                require(stamp == receipt and info["level"] == spec["level"], "receipt")
                a, b = read(info, tape, name, spec.get("arm"))
                seen.append(a)
            require(seen[0] == seen[1], "receiver")
            yield name, key, spec, a, b
