"""Complete small-sphere sharp comparisons on deposited enrollment, home loads and priorities."""

import json
from collections import Counter
from hashlib import sha256
from pathlib import Path

import numpy as np

from ..reciprocal_seam import engine
from ..reciprocal_seam.electric_archive import ABSENT
from ..reciprocal_seam_v4 import source
from . import RELEASE, detector
from .dynamics import LOADS, Q
from .sharp import decision, draw, stock

HERE = Path(__file__).resolve().parent
PINS = json.loads((HERE / "preparations.json").read_bytes())


def preparation(level, mounted=False):
    """Read primary inputs. Keep v3 outputs for controls only."""
    pin = PINS["levels"][str(level)]
    file = source.RUNS / f"level{level}-seed{source.SEED}.npz"
    if (
        PINS["seed"] != source.SEED
        or PINS["release"] != source.RELEASE
        or source.digest(file) != pin["archive"]
    ):
        raise ValueError("Preparation does not match the released archive")
    if mounted:
        f = source.MANIFEST.parent.parent / f"level{level}" / "manifest.json"
        m = json.loads(f.read_bytes())
        if (
            source.digest(f) != pin["manifest"]
            or m["seed"] != source.SEED
            or m["release"] != source.RELEASE
            or source.digest(f.parent / file.name) != pin["archive"]
            or m["files"][f"level{level}/{file.name}"]["sha256"] != pin["archive"]
        ):
            raise ValueError("Mounted preparation did not match")
    with np.load(file, allow_pickle=False) as z:
        return {
            k: z[k]
            for k in ["neighbors", "reverse", "mouths", "primary_rows", "electric"]
        }


def bookings(graph, back, mouths, rows, visits, electric):
    """Apply the exclusive sibling offer to every home, including all refusals."""
    ballot = np.ascontiguousarray(rows[:, 14:22]).view("<u8").ravel()
    winners = {}
    for i, row in enumerate(rows):
        j = i // 4 * 4 + (0 if i % 4 == 3 else 3)
        s = graph[i].tolist().index(j)
        row[23] = s
        if row[4 + s] >> 4 != 3:
            family = i // 4
            if family not in winners or ballot[i] > ballot[winners[family]]:
                winners[family] = i

    def frame(i, s):
        return detector.table()["frame"][(*sorted(mouths[i]), mouths[i, s])]

    def status(i):
        r = rows[i]
        ref = int(visits[i, 11])
        if not ref:
            return 2
        if ref >= 3:
            return ref + 6
        partner = int(graph[i, r[3]]) if ref == 2 else None
        if partner is not None and i > partner:
            return 3
        s = int(r[23])
        if r[4 + s] >> 4 == 3:
            return 4
        if winners[i // 4] != i:
            return 7
        j, t = int(graph[i, s]), int(back[i, s])
        if rows[j, 2] == 2 and j != partner:
            return 8
        if frame(i, s) == 255 or frame(j, t) == 255:
            return 5
        delta = int(electric[j, 6]) - int(electric[i, 6])
        for owner, slot, change in ((i, s, delta), (j, t, -delta)):
            start = int(electric[owner, slot])
            if start == ABSENT or electric[owner, 7] != ABSENT:
                raise ValueError("Unenrolled or overlapping appointment")
            electric[owner, 3:5] = start + change, start
            electric[owner, 7] = slot
        return 1

    for i, row in enumerate(rows):
        row[22] = status(i)


def sharp_pass(board, shot=0):
    """Compile local reports and stationary-reference facts on complete spheres."""
    graph, back, rows = (
        board["neighbors"],
        board["reverse"],
        board["primary_rows"].copy(),
    )
    n = len(rows)
    seed = source.SEED
    ports, loads = engine.native_inputs(graph, back, rows)
    initial = [stock(x, seed, shot, i) for i, x in enumerate(loads)]
    if shot == 0 and [Q[a] for a in initial] != board["electric"][:, 5].tolist():
        raise ValueError("Initial electric meter disagrees with archive")
    word = initial.copy()
    # A stationary formed reference needs its actual reciprocal mate.
    source_type = [int(x == 1) for x in loads]
    moved = [False] * n
    mate = [None] * n
    rows[:, 1:7] = 255
    rows[:, 22:] = 255
    rows[:, 47] = 1
    visits = np.full((n, 12), 255, dtype="u1")
    visits[:, 0] = word
    electric = np.full((n, 8), ABSENT, dtype="i1")
    electric[:, 5] = [Q[x] for x in word]
    depth = np.ascontiguousarray(rows[:, 8:14]).view("<u2")
    ballot = np.ascontiguousarray(rows[:, 14:22]).view("<u8").ravel()
    # Include abstentions in the deterministic inspection order. They write no material.
    ordered = sorted(
        (
            (int(ballot[i]), int(ballot[j]), i, s, int(j))
            for i, g in enumerate(graph)
            for s, j in enumerate(g)
            if ballot[i] > ballot[j]
        ),
        reverse=True,
    )
    if len(ordered) * 2 != 3 * n:
        raise ValueError("Ballot collision or incomplete sphere")
    last = [0] * n
    for _, _, i, s, j in ordered:
        t = int(back[i, s])
        a, b = word[i], word[j]
        d = int(depth[i, s])
        tag = decision(a, b) if d else 3
        rows[i, 4 + s] = LOADS[a] + 4 * LOADS[b] + 16 * tag
        rows[j, 4 + t] = LOADS[b] + 4 * LOADS[a] + 16 * tag
        if not d:
            continue
        if d <= max(last[i], last[j]):
            raise ValueError("Preparation order disagrees with local priority")
        last[i] = last[j] = d
        term = draw(a, b, 0, i, j, seed, shot)
        x, y = term.left, term.right
        other = draw(b, a, 0, j, i, seed, shot)
        if (other.left, other.right, other.flux) != (y, x, -term.flux):
            raise ValueError("Endpoint computations disagree")
        for owner, slot, out, inc, inn, branch in (
            (i, s, x, term.flux, a, term),
            (j, t, y, other.flux, b, other),
        ):
            visits[owner, 2 + slot] = inn
            visits[owner, 5 + slot] = out
            visits[owner, 8 + slot] = branch.collar[0] if branch.collar else 255
            electric[owner, slot] = inc
        word[i], word[j] = x, y
        if tag == 1:
            mate[i], mate[j] = j, i
            moved[i] = moved[j] = False
            source_type[i] = source_type[j] = 2
        elif tag == 2 and x != a:
            source_type[i], source_type[j] = source_type[j], source_type[i]
            moved[i] = moved[j] = True
    rows[:, 1] = [LOADS[v] for v in word]
    rows[:, 2] = source_type
    visits[:, 1] = word
    electric[:, 6] = [Q[x] for x in word]
    for i, k in enumerate(source_type):
        ref = k
        if k and moved[i]:
            ref = 2 + k
        elif k == 2:
            rows[i, 3] = graph[i].tolist().index(mate[i])
            if moved[mate[i]] or mate[mate[i]] != i:
                ref = 5
        visits[i, 11] = ref
    bookings(graph, back, board["mouths"], rows, visits, electric)
    detector.read(rows, graph, back, board["mouths"])
    return rows, visits, electric, ports


def journal_inputs(graph, back, rows):
    """Validate the v5 input flags before adapting the sharp home fields to the journal."""
    tags = rows[:, 4:7] >> 4
    pair = rows[:, 4:7].astype(int)
    gaps = np.abs((pair & 3) - ((pair >> 2) & 3))
    expected = np.where(gaps == 2, 1, np.where(gaps == 1, 2, 0))
    if np.any((tags != 3) & (tags != expected)):
        raise ValueError("Primary classification disagrees with a recorded pair")
    # Only the sharp preparation loads, enrollment and order enter the journal.
    home = rows.copy()
    home[:, 4:7] &= np.where(tags == 2, 15, 255).astype("u1")
    return engine.native_inputs(graph, back, home)


def measured(board, rows, visits, electric):
    """Read both ends without consulting the addressed choices or the branch kernel."""
    graph, back = board["neighbors"], board["reverse"]
    ports, loads = journal_inputs(graph, back, rows)
    levels = np.array(LOADS)
    charge = np.array(Q)
    owners = np.arange(len(rows))[:, None]
    pair = rows[:, 4:7]
    tags = pair >> 4
    mask = tags != 3
    peer = graph[mask]
    rev = back[mask]
    a, b = visits[:, 2:5], visits[:, 5:8]
    c = visits[:, 8:11]
    current = electric[:, :3]
    if not (
        np.all(a[~mask] == 255)
        and np.all(b[~mask] == 255)
        and np.all(c[~mask] == 255)
        and np.all(current[~mask] == ABSENT)
        and np.all(a[mask] < 7)
        and np.all(b[mask] < 7)
    ):
        raise ValueError("Wrong coverage of the sharp visit")
    own = a[mask]
    after = b[mask]
    other = a[peer, rev]
    left, right = levels[own], levels[other]
    high = tags[mask]
    if (
        np.any(left != pair[mask] & 3)
        or np.any((high == 0) & (c[mask] != 255))
        or np.any((high != 0) & (c[mask] > 1))
    ):
        raise ValueError("Invalid joint report or private seam")
    odd = high == 2
    strict = high == 1
    bit = c[mask]
    if (
        np.any(bit[odd] + c[peer, rev][odd] != 1)
        or np.any(bit[strict] != c[peer, rev][strict])
        or np.any(levels[after] != (left + right) // 2 + np.where(odd, bit, 0))
        or np.any((~strict) & (after != np.where(levels[after] == left, own, other)))
        or np.any(strict & ~np.isin(after, [4, 5]))
        or np.any(strict & (after + b[peer, rev] != 9))
    ):
        raise ValueError("Material branch and paired readings disagree")
    if (
        np.any(current[mask] != -current[peer, rev])
        or np.any(current[mask] != charge[after] - charge[own])
        or np.any(charge[visits[:, :2]] != electric[:, 5:7])
        or np.any(levels[visits[:, :2]] != rows[:, :2])
        or np.any(
            np.where(mask, current, 0).sum(axis=1) != electric[:, 6] - electric[:, 5]
        )
    ):
        raise ValueError("Signed current and stock charge disagree")
    depth = np.ascontiguousarray(rows[:, 8:14]).view("<u2")
    ordered = []
    for i, p in enumerate(ports):
        label = visits[i, 0]
        for s, j in sorted(p, key=lambda link: depth[i, link[0]]):
            if a[i, s] != label:
                raise ValueError("The local loads do not follow one another")
            label = b[i, s]
            if i < j:
                ordered.append((int(depth[i, s]), i, j))
        if label != visits[i, 1]:
            raise ValueError("The final receipt does not give the terminal label")
    registered = rows[:, 22] == 1
    booked = np.flatnonzero(registered)
    route = rows[booked, 23]
    receivers = graph[booked, route]
    returns = back[booked, route]
    if (
        np.unique(np.concatenate([booked, receivers])).size != len(booked) * 2
        or np.any(electric[booked, 7] != route)
        or np.any(electric[receivers, 7] != returns)
        or np.any(electric[booked, 4] != current[booked, route])
        or np.any(
            electric[booked, 3] - electric[booked, 4]
            != electric[receivers, 6] - electric[booked, 6]
        )
        or np.any(electric[booked, 3:5] != -electric[receivers, 3:5])
    ):
        raise ValueError("Reciprocal booked field comparison failed")
    gap = np.abs(rows[:, 1, None].astype(int) - rows[graph, 1])
    residual = Counter(map(int, gap[mask & (owners < graph)]))
    counts = (np.bincount(tags.ravel(), minlength=4) // 2).tolist()
    if (
        sum(x * x for x in loads) - sum(int(x) ** 2 for x in rows[:, 1])
        != 2 * counts[1]
    ):
        raise ValueError("Strict comparison count disagrees with the measured drop")
    work = {
        str(tag): int(np.square(current[tags == tag], dtype=np.int64).sum()) // 2
        for tag in (1, 2)
    }
    stats = {
        "offers": sum(counts),
        "equal_strict_odd_abstained": counts,
        "odd_exchanges": int(np.count_nonzero(odd & (own != after))) // 2,
        "nonzero_flux_strict_odd": [
            int(np.count_nonzero(current[tags == tag])) // 2 for tag in (1, 2)
        ],
        "electric_price_numerator_over_18": work,
        "residual_strict": residual[2],
        "residual_odd": residual[1],
        "appointment_status": np.bincount(rows[:, 22], minlength=12).tolist(),
        "reference_class": np.bincount(visits[:, 11], minlength=6).tolist(),
        "granted_held_formed": np.bincount(visits[booked, 11], minlength=3)[
            1:
        ].tolist(),
        "granted_changed_charge": int(
            np.count_nonzero(electric[booked, 3] != electric[booked, 4])
        ),
    }
    return ports, loads, [(i, j) for _, i, j in sorted(ordered)], stats


def public_home(board, rows, electric, observer):
    """Matched local reports. Neither the private placement bit nor a hidden internal label is read."""
    if not 0 <= observer < len(rows):
        raise ValueError("Observer index outside the complete sphere")
    row = rows[observer]
    depth = np.ascontiguousarray(row[8:14]).view("<u2")
    journal = []
    for s in np.argsort(depth):
        if not depth[s]:
            continue
        receipt = int(row[4 + s])
        journal.append(
            {
                "peer": int(board["neighbors"][observer, s]),
                "loads": [receipt & 3, (receipt >> 2) & 3],
                "outward_shift": int(electric[observer, s]),
            }
        )
    return {
        "owner": observer,
        "home": int(row[0]),
        "local_order": journal,
        "terminal_load": int(row[1]),
        "appointment": int(row[22]),
        "booked_flux_out_and_back": electric[observer, 3:5].tolist()
        if row[22] == 1
        else None,
    }


def census(level, mounted=False, collider=None):
    from .marginals import exact

    board = preparation(level, mounted)
    rows, visits, electric, _ = sharp_pass(board)
    records = {"rows.u8": rows, "visits.u8": visits, "electric.i8": electric}
    if collider is not None:
        folder = Path(collider) / f"level{level}"
        if (folder / "material").is_dir():
            folder = folder / "material"
        for name, array in records.items():
            if array.tobytes() != (folder / name).read_bytes():
                raise ValueError(f"Collider Level {level} {name} mismatch")
    ports, loads, ordered, stats = measured(board, rows, visits, electric)
    ref = board["primary_rows"]
    matched = (ref[:, 22] == 1) & (rows[:, 22] == 1)
    old = (ref[:, 22] == 1) & (ref[:, 2] == 1)
    previous = {
        "all_grants": int(np.sum(ref[:, 22] == 1)),
        "grants_at_same_address": int(matched.sum()),
        "held_grants": int(old.sum()),
        "original_held_source_missing": int(np.sum(old & (visits[:, 11] != 1))),
        "source_no_single": int(np.sum(old & (rows[:, 1] != 1))),
    }
    journal = engine.simulate(ports, loads)
    if journal["journal_sha256"] != PINS["levels"][str(level)]["journal"]:
        raise ValueError("The preparation journal changed")
    return {
        "level": level,
        "holders": len(rows),
        "sha256": {k: sha256(v.tobytes()).hexdigest() for k, v in records.items()},
        "home_seals": journal["terminal_seals"],
        "components": journal["component_sizes"],
        "observer_0_seal": engine.observer_journal(ports, loads, 0)["seal_version"],
        "observer_0": public_home(board, rows, electric, 0),
        "sharp": stats,
        "archive_control": previous,
        "exact": exact(board, ordered),
    }


def run(mounted=False, collider=None):
    return {
        "law_release": RELEASE,
        "passes": 1,
        "shot": 0,
        "preparations": PINS,
        "spheres": [census(n, mounted, collider) for n in range(1, 5)],
    }
