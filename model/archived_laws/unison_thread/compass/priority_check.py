"""Replay next appointment decisions on both deliveries of the late L3 windows.

The two replacements are controls on the priority function. They generate
neither new histories nor new measurements. A change to a closing report
would change its journal commitment even when no appointment depends on it.
"""

import json
from pathlib import Path
import sys

import numpy as np

from ...chime import sphere
from ...unison_shuttle.law import appointments, priority
from . import archive, late


def check(info, tape):
    base = appointments(info)
    # Undo ballot sorting to address the permanent lower-to-upper edge columns.
    a, b = np.asarray(base[1])[np.argsort(base[2])].T
    if not (a < b).all():
        raise ValueError("wrong edge orientation")
    lab = tape["lab"]
    t, n, _ = lab.shape
    codes = sphere._codes(info).reshape(n, t, 3).transpose(1, 0, 2).astype(int)
    final = codes[:, :, 2] // 3 % 3
    np.testing.assert_array_equal(final[:-1], codes[1:, :, 0] // 27)
    eligible = premature = changed = 0
    for i in range(late.FIRST - 1, t - 1):
        loads = final[i]
        equal = loads[a] == loads[b]
        eligible += int(equal.sum())
        # Equality just after the pair met can disappear at a later contact.
        slots = (lab[i, a] == b[:, None]).argmax(1)
        np.testing.assert_array_equal(lab[i, a, slots], b)
        contact = codes[i, a, slots]
        premature += int(((contact // 3 % 3 == contact % 3) & ~equal).sum())

        close = tape["close"][i]
        visits, pairs, ids = priority(base, loads, close)
        if visits != lab[i + 1].tolist():
            raise ValueError("did not recover the recorded visits")
        extreme = np.where(equal, -np.copysign(1e6, close), close)
        other, order, idx = priority(base, loads, extreme)
        if visits != other or pairs != order or not np.array_equal(ids, idx):
            raise ValueError("eligible reading changed priority")
        # Count actual changes to a home's visit order, even if the global
        # sort could also swap disjoint edges without changing any visit.
        reverse = np.where(equal, close, -close)
        changed += int(visits != priority(base, loads, reverse)[0])
    return dict(
        transitions=t - late.FIRST,
        eligible_edge_closes=eligible,
        false_eligibles_using_contact_equality=premature,
        equal_extreme_unchanged_orders=t - late.FIRST,
        unequal_negation_changed_visits=changed,
    )


def report(root):
    digest = archive.digest(root / "manifest.json")
    hashes = json.loads((archive.ROOT / "hashes.json").read_bytes())
    if digest != hashes["manifest.json"] or digest != archive.digest(
        archive.ROOT / "manifest.json"
    ):
        raise ValueError("different full archive")
    starts = {}
    for key in archive.cases():
        if not key.startswith("L3-"):
            continue
        # Each receiver's seal is verified in deliveries. Their identical
        # decision inputs count as one record of each transition.
        (info, tape), (other, copy) = late.deliveries(key, root)
        if info != other:
            raise ValueError("different contacts")
        for name in ("lab", "close"):
            np.testing.assert_array_equal(tape[name], copy[name], strict=True)
        starts[key] = check(info, tape)
        del tape, copy
    return dict(
        manifest=digest,
        plan=archive.digest(archive.HERE / "SECOND_PLAN.md"),
        receivers=[0, 1279],
        first=late.FIRST,
        starts=starts,
    )


if __name__ == "__main__":
    print(json.dumps(report(Path(sys.argv[1])), indent=1))
