"""Replay every saved input on Shuttle's pre-experiment simulator.

Run with python -m model.candidate_laws.unison_shuttle.circulation.replay
in a checkout containing the pinned commit. Only the simulator file is
loaded from Git. Its usual imported dependencies come from the checkout.
No route, loads, transfer instructions or archived outputs enter the proxy.
"""

from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import numpy as np

HERE = Path(__file__).parent
ARCHIVE = HERE / "sample"
SOURCE = "e3e3f705a0f4009b1275636b0bab8377f1ec0342:model/candidate_laws/unison_shuttle/law.py"
SHA = "24cf4d55f999d2df183647c347ba83b8ec996af4a28ef2da0f9253088dfe03e7"
MANIFEST = "f4769200b66a07e55e9062dea42d56ff130cb88f170ba048eea7bd2c162120f7"
SEED = 4912
ARMS = ("quiet", "forward", "backward", "return", "wait")


def pinned(source):
    if sha256(source).hexdigest() != SHA:
        raise ValueError("different simulator source")
    with TemporaryDirectory() as folder:
        path = Path(folder) / "law.py"
        path.write_bytes(source)
        name = __package__.rsplit(".", 1)[0] + "._prior_shuttle"
        spec = spec_from_file_location(name, path)
        law = module_from_spec(spec)
        spec.loader.exec_module(law)
    return law


class Offers:
    """Same RNG stream. A mask transposes the two original draws on named edges."""

    def __init__(self, rows):
        blocks = [bytes.fromhex(row) for row in rows]
        if any(len(b) != 15 for b in blocks):
            raise ValueError("one bit per contact required")
        self.masks = np.unpackbits(
            np.frombuffer(b"".join(blocks), dtype=np.uint8)
        ).reshape(-1, 120)
        self.stream = np.random.default_rng(SEED)
        self.integers = self.stream.integers
        self.permutation = self.stream.permutation
        self.calls = 0

    def normal(self, *, size):
        t, stage = divmod(self.calls, 3)
        if size != ((2, 120), (42, 4), 120)[stage]:
            raise ValueError("unexpected order of Gaussian draws")
        self.calls += 1
        data = self.stream.normal(size=size)
        if stage == 0 and t < len(self.masks):
            columns = np.nonzero(self.masks[t])[0]
            data[:, columns] = data[::-1, columns]
        return data


class LocalNumPy:
    """Replace only the pinned module's local np binding."""

    def __init__(self, offers):
        self.random = SimpleNamespace(
            default_rng=lambda seed: offers
            if seed == SEED
            else np.random.default_rng(seed)
        )

    def __getattr__(self, key):
        return getattr(np, key)


def compare(folder, pin, log, tape, book):
    files = pin["files"]
    if set(files) != {"home.json", "pass.npz", "versions.npz"}:
        raise ValueError("unexpected native file set")
    for name, expected in files.items():
        if sha256((folder / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"changed {name}")
    canonical = json.dumps(log, sort_keys=True, separators=(",", ":")) + "\n"
    if canonical.encode() != (folder / "home.json").read_bytes():
        raise ValueError("different home records")
    for name, actual in (("pass.npz", tape), ("versions.npz", book)):
        with np.load(folder / name, allow_pickle=False) as saved:
            if sorted(saved.files) != sorted(actual):
                raise ValueError(f"different {name} columns")
            for key, new in actual.items():
                old = saved[key]
                if (
                    old.dtype != new.dtype
                    or old.shape != new.shape
                    or old.tobytes() != new.tobytes()
                ):
                    raise ValueError(f"different {name} column {key}")


def replay(law, arm, pin):
    masks = pin["raw_swaps"]
    if len(masks) != (0 if arm == "quiet" else 228):
        raise ValueError("wrong conditioned length")
    offers = Offers(masks)
    original = law.np
    try:
        law.np = LocalNumPy(offers)
        log, tape, book = law.simulate(1, SEED, 0, late=True)
    finally:
        law.np = original
    t = log["passes"]
    if t != pin["writes"] or t < len(masks) or offers.calls != 3 * t:
        raise ValueError("different draw or stop count")
    return log, tape, book


def cases():
    raw = (ARCHIVE / "manifest.json").read_bytes()
    if sha256(raw).hexdigest() != MANIFEST:
        raise ValueError("changed circulation manifest")
    cases = json.loads(raw)["cases"]
    if set(cases) != {f"shuttle/L1-{SEED}/{a}" for a in ARMS}:
        raise ValueError("incomplete circulation sample")
    return cases


def main():
    source = subprocess.check_output(["git", "show", SOURCE], cwd=HERE)
    law = pinned(source)
    panel = cases()
    for arm in ARMS:
        key = f"shuttle/L1-{SEED}/{arm}"
        pin = panel[key]
        compare(ARCHIVE / key, pin, *replay(law, arm, pin))
        print(arm, pin["writes"], "writes verified")


if __name__ == "__main__":
    main()
