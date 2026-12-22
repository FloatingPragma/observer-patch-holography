"""One-pair feedback, plus two matched preparations for receiver 8."""

from pathlib import Path
import sys
import numpy as np
from . import feedback, settle as s

VIEW = s.HERE / "twin_view"
BOOK = {str(seed): seed for seed in range(1701001, 1701257)}
ARMS = ("original", "reflected", "frozen")


def pin():
    return dict(**feedback.pin(), twin=s.digest(s.HERE / "TWIN_PLAN.md"))


def one(job):
    kernel, root, key, seed = job
    homes, edges, *_ = s.rings(1)
    ring = homes[0]
    np.testing.assert_array_equal(ring, [0, 4, 8, 12, 16])
    edge = edges[0, 0]
    base = None
    original = None
    rows = {}
    packets = {}
    for arm in ARMS:
        sample, mask = feedback.execute(
            kernel,
            "live",
            seed,
            single=True,
            mirror=arm != "original",
            frozen=base if arm == "frozen" else None,
        )
        seals = s.run.check_copies(*sample)
        head, tape, hand, seal = s.law.deliver(*sample, 8)
        if seal["active_sha256"] != seals[0]["active_sha256"] or "seed" in head:
            raise ValueError("different history")
        n = head["passes"]
        if np.delete(mask, edge).any():
            raise ValueError("changed extra pair")
        if arm == "original":
            original = (head, tape, hand)
            base = mask
        else:
            info, meter, signs = original
            count = info["passes"] if arm == "frozen" else min(info["passes"], 1)
            if arm == "frozen" and info != head:
                raise ValueError("frozen contact history changed")
            if n < count or bool(n >= 2) != bool(info["passes"] >= 2):
                raise ValueError("wrong prefix")

            def codes(z):
                return s.reader.sphere._codes(z).reshape(80, z["passes"], 3)[:, :count]

            np.testing.assert_array_equal(codes(info), codes(head))
            np.testing.assert_array_equal(signs[:count], hand[:count])
            for field, values in meter.items():
                expected = values[:count].copy()
                if count and field in ("lo", "hi"):
                    expected[0, edge] = -meter["hi" if field == "lo" else "lo"][0, edge]
                np.testing.assert_array_equal(expected, tape[field][:count])
            if n >= 2:
                for field in ("lo", "hi", "rate", "lab"):
                    expected = meter[field][1].copy()
                    if field in ("lo", "hi") and arm == "reflected":
                        expected[edge] = meter["hi" if field == "lo" else "lo"][1, edge]
                    np.testing.assert_array_equal(expected, tape[field][1])
        codes_all = s.reader.sphere._codes(head).reshape(80, n, 3).transpose(1, 0, 2)
        data = dict(
            word=codes_all[:2, ring],
            lab=tape["lab"][:2, ring].astype("u1"),
            offer=np.stack([tape[k][:2, edges[0]] for k in ("lo", "hi")], axis=-1),
            close=tape["close"][:2, edges[0]],
            rate=tape["rate"][:2, 0],
            hand=hand[:2, ring],
        )
        packets.update({arm + "_" + k: v for k, v in data.items()})
        rows[arm] = dict(
            writes=n,
            strict=head["strict_repairs"],
            swapped=bool(mask[edge]),
            full=feedback.full_digest(sample),
            seals=[*seals, seal],
        )
    file = root / (key + ".npz")
    np.savez_compressed(file, **packets)
    if seed % 32 == 0:
        print(key, flush=True)
    return key, dict(arms=rows, file=s.digest(file))


if __name__ == "__main__":
    s.repeat.generate(Path(sys.argv[1]), Path(sys.argv[2]), BOOK, pin(), task=one)
