"""Reconstruct the native sibling reservations without access to a terminal or electrode reading."""

import argparse
from collections import Counter
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...coupled.gauge.pointed_chart import choose_frame, AmbiguousFrame
from .archived_gate_comparison import (
    ARCHIVE,
    EXPECTED_MANIFEST,
    HERE,
    RUN,
    canonical,
    check,
)


def read_panel(archive):
    folder = archive / RUN
    raw = (folder / "manifest.json").read_bytes()
    check(sha256(raw).hexdigest() == EXPECTED_MANIFEST, "Different native acquisition")
    native = json.loads(raw)
    law = HERE.parents[1]
    check(
        sha256((law / "coupled/coupled_run.cpp").read_bytes()).hexdigest()
        == native["native_kernel_sha256"],
        "Different native scheduler",
    )
    n = native["owners"]

    def array(file, dtype, width):
        path = folder / "material" / file
        check(
            path.stat().st_size == n * width * np.dtype(dtype).itemsize,
            "Bad array layout",
        )
        return np.memmap(path, mode="r", dtype=dtype, shape=(n, width))

    rows = array("rows.u8", "u1", 48)
    keys = array("keys.u64", "<u8", 1)[:, 0]
    graph = array("neighbors.u32", "<u4", 3)
    reverse = array("reverse.u8", "u1", 3)
    core = array("core-mask.u8", "u1", 1)[:, 0]
    mouths = array("ports.u8", "u1", 3)
    proper = tuple(
        tuple(g["map"])
        for g in json.loads((law / "coupled/gauge/atomic-rechart.json").read_bytes())[
            "port_maps_and_native_word_witnesses"
        ]
    )

    @lru_cache(maxsize=None)
    def gate(row):
        key = int(keys[row])
        target_key = (key // 4) * 4 + (0 if key % 4 == 3 else 3)
        choices = [
            (slot, int(peer))
            for slot, peer in enumerate(graph[row])
            if peer < n and keys[peer] == target_key
        ]
        check(len(choices) == 1, "Missing or ambiguous sibling in test window")
        slot, peer = choices[0]
        back = int(reverse[row, slot])
        check(
            graph[peer, back] == row and reverse[peer, back] == slot,
            "Nonreciprocal proposal",
        )
        enrolled = bool((int(rows[row, 7]) >> slot) & (int(rows[peer, 7]) >> back) & 1)
        return slot, peer, back, enrolled

    @lru_cache(maxsize=None)
    def chart_ready(ports, pointed):
        try:
            choose_frame(proper, ports, pointed)
        except AmbiguousFrame:
            return False
        return True

    forecasts = []
    for a in range(n // 2, n // 2 + 512):
        s, b, t, consent = gate(a)
        if rows[a, 0] != 1 or rows[b, 0] != 1:
            continue
        surrounding = {a, b, *map(int, graph[a]), *map(int, graph[b])}
        if any(site >= n or not core[site] for site in surrounding):
            continue
        centre = a if int(keys[a]) % 4 == 3 else b
        star = [centre, *map(int, graph[centre])]
        check(
            len({int(keys[i]) // 4 for i in star}) == 1
            and len({int(keys[i]) % 4 for i in star}) == 4,
            "Wrong sibling star",
        )
        offers = [
            (int.from_bytes(rows[x, 14:22].tobytes(), "little"), x)
            for x in star
            if gate(x)[3]
        ]
        check(
            len(set(ballot for ballot, _ in offers)) == len(offers),
            "Tied sealed ballots",
        )
        winner = max(offers)[1] if offers else None
        if not consent:
            status = 4
        elif winner != a:
            status = 7
        elif not all(
            chart_ready(tuple(p), p[slot])
            for p, slot in ((mouths[a], s), (mouths[b], t))
        ):
            status = 5
        else:
            status = 1
        # Both homes started single. The native primary guard cannot consume either.
        forecasts.append(
            dict(
                source=a,
                receiver=b,
                slot=s,
                return_slot=t,
                disposition=status,
                consenting_bidders=len(offers),
                winning_row=winner,
                lowest_instead_of_highest=(min(offers)[1] if offers else None),
            )
        )
    frozen = sha256(canonical(forecasts)).hexdigest()

    # Now open the deposited source decision, receiver copies and electric-change receipt.
    companion = json.loads((HERE / "archived-gate-comparison.json").read_bytes())
    check(
        companion["native_manifest_sha256"] == EXPECTED_MANIFEST, "Wrong companion run"
    )
    own = {w["source"]: w for w in companion["cases"]}
    winners = [v for v in forecasts if v["disposition"] == 1]
    check(set(own) == {v["source"] for v in winners}, "Independent cohorts differ")
    for v in forecasts:
        a, b, s, t = (v[k] for k in ("source", "receiver", "slot", "return_slot"))
        check(
            rows[a, 22] == v["disposition"] and rows[a, 23] == s and rows[a, 47] == 1,
            "Sealed eligibility and deposited disposition disagree",
        )
        if v["disposition"] == 1:
            check(
                rows[a, 25] == mouths[a, s]
                and rows[a, 26] == mouths[b, t]
                and rows[b, 37 + t] == 8 + 2 * int(rows[a, 31]) + int(rows[a, 32]),
                "Receiving copy or registered material port differs",
            )
        else:
            check(a not in own, "A refused offer was counted as a transfer")
    changes = Counter(w["source_change_thirds"] for w in own.values())
    return dict(
        run=RUN,
        native_manifest_sha256=EXPECTED_MANIFEST,
        native_material_kernel_sha256=native["native_kernel_sha256"],
        prediction_digest=frozen,
        source_rows=512,
        retained_pair_opportunities=len(forecasts),
        dispositions=dict(sorted(Counter(v["disposition"] for v in forecasts).items())),
        granted_with_competing_offers=sum(v["consenting_bidders"] > 1 for v in winners),
        grants_changed_by_reversing_ballot_order=sum(
            v["lowest_instead_of_highest"] != v["source"] for v in winners
        ),
        signed_changes_at_granted_sources_thirds=dict(sorted(changes.items())),
        fractional_transfers=sum(count for q, count in changes.items() if q % 3),
        offers=forecasts,
        scope="The original sharp archive uses its own local eligibility, mutual offers and ballot to choose the reservation. The electric out-and-back is a registered diagnostic on seeded stocks. This comparison reconstructs the gate choice and differential electrode history; it does not measure an absolute original balance or spatial colour field.",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=ARCHIVE)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    r = read_panel(args.archive)
    packet = HERE / "observer-reservations.json"
    content = json.dumps(r, indent=2) + "\n"
    if args.verify:
        check(content == packet.read_text(), "Reservation audit changed")
    else:
        packet.write_text(content)
    print({k: v for k, v in r.items() if k not in ("offers", "scope")})
