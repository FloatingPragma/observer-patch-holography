"""Online local conditioning followed by independent masked replay of all repairs."""

from contextlib import contextmanager
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import json
import sys
import numpy as np

from ...unison import versions
from ...unison_shuttle import law as shuttle
from . import settle as s, read

BOOK = {
    f"{tag}-{seed}": (tag, seed)
    for tag, start, count in [("live", 1690001, 2048), ("control", 1693001, 512)]
    for seed in range(start, start + count)
}
VIEW = s.HERE / "feedback_view"


def pin():
    return dict(**s.pin(), feedback=s.digest(s.HERE / "REPLY_PLAN.md"))


def decision(offers, rate):
    """At each B independently, no other home or remote offer is visible."""
    _, _, rev, port = s.rings(1)
    h = np.where(read.local_score(port, rev, offers, rate, 2) >= 0, 1, -1)
    k = np.sign(offers[:, 0].sum(-1)).astype(int)
    if not k.all():
        raise ValueError("key tie")
    return k * h


@contextmanager
def condition(seed, *, single=False, mirror=False, frozen=None, replay=False):
    """Read the committed report. Order the specified fresh pairs on write 2."""
    homes, edges, _, _ = s.rings(1)
    if not np.all(homes[:, 0] < homes[:, 1]):
        raise ValueError("orientation")
    original = versions.Versions.repair
    record = {}

    def commit(writer, codes, lo, hi, rate, close, flag, lab=None):
        result = original(writer, codes, lo, hi, rate, close, flag, lab)
        if "ask" not in record:
            ids = edges[:, [0, 4]]
            record["ask"] = decision(np.stack((lo[ids], hi[ids]), axis=-1), rate[:12])
        return result

    class Offered(np.random.Generator):
        writes = 0

        def normal(self, *, size):
            q = super().normal(size=size)
            if size == (2, 120):
                self.writes += 1
                if self.writes == 1 and mirror:
                    edge = edges[0, 0]
                    q[:, edge] = -q[::-1, edge].copy()
                if self.writes == 2 and not replay:
                    # The left endpoint is B, the right endpoint M.
                    ids = edges[: 1 if single else 12, 0]
                    if frozen is None:
                        flip = (q[1, ids] > q[0, ids]) != (
                            record["ask"][: len(ids)] > 0
                        )
                        mask = np.zeros(120, bool)
                        mask[ids] = flip
                    else:
                        mask = frozen.copy()
                    q[:, mask] = q[::-1, mask].copy()
                    record["mask"] = mask
            elif size not in (120, (42, 4)):
                raise ValueError("unexpected detector")
            return q

    def opening(key):
        if key != seed or record:
            raise ValueError("wrong draw")
        shuttle.np = np
        record["rng"] = Offered(np.random.default_rng(key).bit_generator)
        return record["rng"]

    proxy = SimpleNamespace(random=SimpleNamespace(default_rng=opening))
    with (
        patch.object(versions.Versions, "repair", original if replay else commit),
        patch.object(shuttle, "np", proxy),
    ):
        yield record


def execute(kernel, tag, seed, *, single=False, mirror=False, frozen=None):
    mask = np.zeros(120, bool)
    if tag == "live":
        with condition(seed, single=single, mirror=mirror, frozen=frozen) as inputs:
            sample = s.law.settle(1, seed, kernel)
        n = sample[0]["passes"]
        if inputs["rng"].writes != n or (n >= 2) != ("mask" in inputs):
            raise ValueError("missed setting")
        if n >= 2:
            mask = inputs["mask"]
    elif tag == "control":
        sample = s.law.settle(1, seed, kernel)
    else:
        raise ValueError("arm")

    def replay(index, pairs, ids, loads):
        if index == 1 and mask.any():
            return "swap", mask.copy()
        return None

    from contextlib import nullcontext

    with (
        condition(seed, mirror=True, replay=True) if mirror else nullcontext(),
        versions.active_reads(s.law.trigger),
    ):
        other = s.law._tag(*shuttle.simulate(1, seed, 0, late=True, offer_order=replay))
    s.check_replay(sample, other)
    return sample, mask


def one(job):
    kernel, root, key, (tag, seed) = job
    sample, mask = execute(kernel, tag, seed)
    seals = s.run.check_copies(*sample)
    head, tape, _, seal = s.law.deliver(*sample, 0)
    if seal != seals[0] or "seed" in head:
        raise ValueError("receiver")
    homes, edges, _, _ = s.rings(1)
    n = head["passes"]
    word = s.reader.sphere._codes(head).reshape(80, n, 3).transpose(1, 0, 2)
    out = dict(
        word=word[:2, homes],
        lab=tape["lab"][:2, homes].astype("u1"),
        offer=np.stack([tape[k][:2, edges] for k in ("lo", "hi")], axis=-1),
        rate=tape["rate"][:1, :12],
        swapped=mask[edges[:, 0]],
    )
    if tag == "live" and n >= 2:
        goal = decision(out["offer"][0][:, [0, 4]], out["rate"][0])
        np.testing.assert_array_equal(goal, -read.bit(out["offer"][1, :, 0]))
    file = root / (key + ".npz")
    np.savez_compressed(file, **out)
    if seed % 128 == 0:
        print(key, n, flush=True)
    return key, dict(
        writes=n,
        strict=head["strict_repairs"],
        seals=seals,
        full=full_digest(sample),
        file=s.digest(file),
    )


def full_digest(sample):
    full = s.sha256(
        json.dumps(sample[0], sort_keys=True, separators=(",", ":")).encode()
    )
    for item in sample[1:]:
        for name in sorted(item):
            a = item[name]
            full.update(str((name, a.shape, a.dtype.str)).encode())
            full.update(a.tobytes())
    return full.hexdigest()


if __name__ == "__main__":
    s.repeat.generate(Path(sys.argv[1]), Path(sys.argv[2]), BOOK, pin(), task=one)
