"""Compare earlier cross-family transfers with the two later idle readings."""

import argparse
import itertools
import json
from hashlib import sha256
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam_v5.cloud import archive
from model.candidate_laws.reciprocal_seam_v5.detector import table
from model.candidate_laws.reciprocal_seam_v5.research.holography.band.acquire import (
    PIN,
    eligible,
)

HERE = Path(__file__).resolve().parent


def paired_chart(t, ports, owners, slots):
    f = []
    for i, s in zip(owners, slots, strict=True):
        f.append(int(t["frame"][(*sorted(ports[i]), ports[i, s])]))
    assert max(f) < 60
    a, b = f if owners[0] < owners[1] else f[::-1]
    c = 2 * int(t["product"][t["inverse"][b], a]) + int(owners[0] > owners[1])
    assert (
        int(t["permutation"][c, ports[owners[0], slots[0]]])
        == ports[owners[1], slots[1]]
    )
    return c


def census(root, level):
    name = f"level{level}"
    campaign = archive.read_verified("campaign.json", PIN)
    pin = campaign["runs"][name]["sha256"]
    record = archive.read_verified(f"{name}/manifest.json", pin, root)
    assert archive.read_verified(f"{name}/manifest.json", pin) == record
    plan = archive.read_verified("inputs.json", archive.INPUTS)
    files = archive.check(name, record, plan)
    assert record["seed"] == 2026120113 and record["shot"] == 0
    n = record["owners"]

    def read(filename, dtype="u1"):
        path = f"{name}/material/{filename}"
        buf = (root / path).read_bytes()
        assert (
            len(buf) == files[path]["bytes"]
            and sha256(buf).hexdigest() == files[path]["sha256"]
        )
        return np.frombuffer(buf, dtype=dtype).reshape(n, -1)

    h = read("rows.u8")
    G = read("neighbors.u32", "<u4")
    back = read("reverse.u8")
    ports = read("ports.u8")
    e = read("electric.i8", "i1")
    rank = h[:, 8:14].view("<u2")
    send = np.flatnonzero(eligible(h) & (h[:, 24] == 31))
    peer = G[send, h[send, 23]]
    assert (send % 4 == 3).all() and (peer == send - 3).all()
    source = np.full(n, -1, dtype=int)
    source[peer] = send
    slots = h[send, 23]
    back_slots = back[send, slots]
    assert np.array_equal(G[peer, back_slots], send)
    assert np.array_equal(h[send, 25], ports[send, slots])
    assert np.array_equal(h[send, 26], ports[peer, back_slots])
    assert np.array_equal(h[send, 25:27], h[send, 27:29])
    # The selection never uses any booked meter value.
    a, s = np.where(
        (source[:, None] >= 0)
        & (source[G] >= 0)
        & (np.arange(n)[:, None] < G)
        & (rank > 0)
    )
    b = G[a, s]
    t = back[a, s]
    assert (a // 4 != b // 4).all()
    last = (rank[a, s] == rank[a].max(axis=1)) & (rank[b, t] == rank[b].max(axis=1))
    result = {
        "level": level,
        "manifest": pin,
        "word31": len(send),
        "bridges": len(a),
        "last_both": int(last.sum()),
    }
    a, s, b, t = [x[last] for x in (a, s, b, t)]
    x, y = source[a], source[b]
    assert np.array_equal(rank[a, s], rank[b, t])
    assert np.array_equal(e[a, s], -e[b, t])
    assert np.array_equal(G[b, t], a)
    current = np.where(rank > 0, e[:, :3], 0)
    terminal = e[:, 5] + current.sum(axis=1)

    def forecast(home, guest):
        opening = e[home, h[home, 23]].astype(int)
        return opening + terminal[guest] - terminal[home], opening

    left = forecast(x, a)
    right = forecast(y, b)
    J = e[a, s].astype(int)
    delta = np.column_stack((left[0], right[0]))
    crossed = J != 0
    # Alternative of dropping that final transfer at both ends at fixed grants.
    control = delta - np.column_stack((J, -J))
    colour = (h[a, 4 + s] >> 4 == 2) & np.isin(abs(J), [1, 4])
    donor = np.where((h[a, 4 + s] & 3) == 1, a, b)
    other = np.where(donor == a, b, a)
    straight = (
        colour & (e[donor, 5] == 1) & (np.count_nonzero(current[donor], axis=1) == 1)
    )
    assert np.all(terminal[other[colour]] == 1)
    # Unseal all four idle meters and both retained copies only here.
    for home, guest, expected in [(x, a, left), (y, b, right)]:
        assert np.array_equal(np.column_stack(expected), e[home, 3:5])
        assert np.array_equal(e[guest, 3:5], -e[home, 3:5])
        copies = 37 + back[home, h[home, 23]]
        assert np.array_equal(h[guest, copies], 8 + 2 * h[home, 31] + h[home, 32])
    assert np.array_equal((control != delta).all(axis=1), crossed)
    assert np.array_equal(terminal, e[:, 6])
    # Sharp labels are kept separate. No colour-selective public report presumed.
    v = read("visits.u8")
    assert (v[send, 11] == 1).all()
    assert np.array_equal(v[donor[straight], 0], v[other[straight], 1])
    assert np.array_equal(
        np.bincount(v[donor[straight], 0], minlength=7)[[0, 4, 5, 6]], np.zeros(4)
    )
    tab = table()
    for u, p, r, q in zip(a[colour], b[colour], s[colour], t[colour], strict=True):
        assert paired_chart(tab, ports, [u, p], [r, q]) == 30
    result.update(
        nonzero=int(crossed.sum()),
        visible_colour=int(colour.sum()),
        sharp_straight=int(straight.sum()),
        sharp_by_label=np.bincount(v[donor[straight], 0], minlength=4)[1:].tolist(),
        sharp_by_mouth={
            str(lo): int(
                (straight & (np.minimum(ports[a, s], ports[b, t]) == lo)).sum()
            )
            for lo in (0, 1, 8)
        },
        predictions_sha256=sha256(
            np.column_stack((x, a, b, y, delta)).astype("<i8").tobytes()
        ).hexdigest(),
    )
    if level == 4:
        (idx,) = np.flatnonzero(colour)
        j = int(idx)
        assert [x[j], a[j], b[j], y[j]] == [5011, 5008, 5088, 5091]
        seq = [int(z[j]) for z in (x, a, b, y)]
        links = []
        for u, w in itertools.pairwise(seq):
            slot = int(np.flatnonzero(G[u] == w)[0])
            peer_slot = int(back[u, slot])
            owners = [u, w]
            slots = [slot, peer_slot]
            links.append(
                {
                    "owners": owners,
                    "slots": slots,
                    "mouths": [int(ports[u, slot]), int(ports[w, peer_slot])],
                    "rank": int(rank[u, slot]),
                    "primary": int(e[u, slot]),
                    "pointed_word": paired_chart(tab, ports, owners, slots),
                }
            )
        assert h[a[j], 4 + s[j]] == 33 and h[b[j], 4 + t[j]] == 36
        ballot = h[:, 14:22].view("<u8").ravel()
        assert ballot[5091] > ballot[5011] > ballot[5088] > ballot[5008]
        result["named"] = {
            "links": links,
            "open_charge": e[seq, 5].tolist(),
            "terminal_charge": terminal[seq].tolist(),
            "sharp_terminal": v[seq, 1].tolist(),
            "bridge_input_loads": [1, 0],
            "booking_status": h[seq, 22].tolist(),
            "appointments": h[seq, 24].tolist(),
            "booked_signs": h[[seq[0], seq[-1]], 31:33].tolist(),
            "predicted": delta[j].tolist(),
            "observed": e[[seq[0], seq[-1]], 3].tolist(),
            "if_stay": control[j].tolist(),
            "returns": e[[seq[0], seq[-1]], 4].tolist(),
        }
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("observations", type=Path)
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    doc = {
        "job": archive.JOB,
        "release": archive.RELEASE,
        "campaign_sha256": PIN,
        "seed": 2026120113,
        "shot": 0,
        "levels": [census(args.observations, k) for k in (4, 8)],
    }
    text = json.dumps(doc, indent=2) + "\n"
    if args.check:
        if text != (HERE / "archive.json").read_text():
            raise SystemExit("Archive comparison changed")
        print("Both cross-family checks agree.")
    else:
        print(text, end="")


if __name__ == "__main__":
    main()
