"""Compare complete neighboring histories after a local polarization change."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from .....row_22.lean_10m_evidence.colour_identity_readout import rotation_bank
from .. import photon_routes_replay as replay
from ..closed_return.__main__ import ARCHIVE, enroll
from ..optical_posting_frontier.__main__ import POPCOUNT, step


OUT = Path(__file__).with_name("receipt.json")
STARTS = (514, 784, 964)


def support(links, tags, gateways):
    """A same-sector nonidentity gateway can change the other endpoint's stock."""
    connects = [
        mobile and tags[a, p] == tags[b, q]
        for a, b, _, _, p, q, mobile in links
    ]
    for i, (_, _, _, _, _, _, mobile) in enumerate(links):
        if not mobile:
            np.testing.assert_allclose(gateways[i], np.broadcast_to(np.eye(3), gateways[i].shape),
                                       atol=1e-13, rtol=0)
    for source in range(len(tags)):
        material = {source}
        for (a, b, *_), live in zip(links, connects, strict=True):
            if live and source in (a, b):
                material.update((a, b))
        assert len(material) <= 2
        words = {
            i for i, (a, b, _, _, p, q, _) in enumerate(links)
            if material.intersection((a, b)) and tags[a, p] == tags[b, q]
        }
        owners = material | {port for i in words for port in links[i][:2]}
        yield sorted(material), sorted(words), sorted(owners)


def run():
    topology, sources, *_ = enroll()
    owners = topology["enrolled_owners"]
    links = topology["enrolled_links"]
    rows = [owner["row"] for owner in owners]
    addresses = tuple(int(owner["address"]) for owner in owners)
    tags = (np.array([owner["sector_word"] for owner in owners])[:, None] >> np.arange(12)) & 1
    clocks = np.array([owner["internal_clock_port"] for owner in owners])
    archive = replay.baseline_words(sources, owners)
    inside = np.array([rotation_bank(*edge) for edge in law.LABELLING])
    gateways = np.array([rotation_bank(edge[4], edge[5]) for edge in links])
    domains = list(support(links, tags, gateways))
    exterior = topology["exterior_identity_gateways"]
    external_readers = {site for site, *_ in exterior}
    for _, _, p, q in exterior:
        turn = rotation_bank(p, q)
        np.testing.assert_allclose(turn, np.broadcast_to(np.eye(3), turn.shape), atol=1e-13, rtol=0)
    # A one-axis real basis cycle changes the polarization preparations
    # while preserving the archived sector label at every altered port.
    change = np.roll(np.eye(3), 1, axis=0)
    lookups = np.arange(len(owners))
    gateway_ids = np.arange(len(links))
    external_cut = (next(i for i, link in enumerate(links) if link[-1]),)
    draw = sim.wide_draws(202)
    baseline = np.zeros((1, len(owners), 12, 3))
    baseline[..., 0] = 1
    changed = None
    windows = []
    for sweep in range(1000):
        if sweep in STARTS:
            changed = np.repeat(baseline, len(owners), axis=0)
            changed[lookups, lookups] = changed[lookups, lookups] @ change
            sign_counts = np.zeros((len(owners), len(links)), dtype=int)
            click_counts = np.zeros((len(owners), len(owners)), dtype=int)
            elapsed = 0
        draws = (
            [draw(sweep, sim.INTERNAL, j, addresses, 8) for j in range(30)],
            np.asarray([draw(sweep, sim.EXTERNAL, ls, (addresses[a],), 8)[0]
                        for a, _, ls, _, _, _, _ in links]),
            draw(sweep, sim.READER, 0, addresses, 24).reshape(len(owners), 2, 12),
        )
        before = step(baseline, sweep, False, inside, links, gateways, draws, tags, clocks, 0, external_cut)
        local, _, words, probability, clicks, intensity, ticks = (data[0] for data in before)
        if sweep+1 in archive:
            archived_words, archived_clicks = archive[sweep+1]
            np.testing.assert_array_equal(local, archived_words[:, :30])
            np.testing.assert_array_equal(clicks, archived_clicks)
            for i, (a, b, ls, rs, *_) in enumerate(links):
                assert archived_words[a, 30+ls] == words[i] == archived_words[b, 30+rs]
        if changed is None:
            continue
        for src, (material, local_words, possible_readers) in enumerate(domains):
            after = step(changed[src:src+1], sweep, False, inside, links, gateways, draws, tags, clocks, 0, external_cut)
            other, _, posted, chance, hits, rate, visits = (data[0] for data in after)
            fixed = np.setdiff1d(lookups, material)
            unchanged = np.setdiff1d(gateway_ids, local_words)
            for original, counterpart in ((local, other), (clicks, hits), (intensity, rate), (ticks, visits),
                                          (baseline[0], changed[src])):
                np.testing.assert_array_equal(original[fixed], counterpart[fixed])
            np.testing.assert_array_equal(words[unchanged], posted[unchanged])
            np.testing.assert_array_equal(probability[unchanged], chance[unchanged])
            for gateway in local_words:
                assert set(links[gateway][:2]).issubset(possible_readers)
            sign_counts[src] += POPCOUNT[words ^ posted]
            click_counts[src] += POPCOUNT[(clicks ^ hits) & 255].sum(axis=1)
            click_counts[src] += POPCOUNT[(clicks ^ hits) >> 8].sum(axis=1)
        elapsed += 1
        if elapsed == replay.LAGS:
            windows.append({"start_sweep": sweep+2-elapsed, "elapsed_sweeps": elapsed,
                            "changed_bits_by_source_and_gateway": sign_counts.tolist(),
                            "changed_terminal_bits_by_source_and_owner": click_counts.tolist()})
            changed = None
    assert len(windows) == len(STARTS)
    assert all(np.any(window["changed_terminal_bits_by_source_and_owner"]) for window in windows)
    assert any(
        counts[i] and set(links[i][:2]).difference(material)
        for window in windows
        for counts, (material, _, _) in zip(window["changed_bits_by_source_and_gateway"], domains, strict=True)
        for i in range(len(links))
    )
    return {"source_sha256": sha256(replay.SOURCE.read_bytes()).hexdigest(),
            "collar_sha256": sha256(ARCHIVE.read_bytes()).hexdigest(), "ordered_owners": rows,
            "links": [[rows[a], rows[b], p, q] for a, b, _, _, p, q, _ in links],
            "partially_archived_owner_rows": [rows[i] for i in sorted(external_readers)],
            "original_archived_sweeps": sorted(archive),
            "comparison_support_for_each_source_in_enrolled_collar": domains, "windows": windows}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n"
    if args.write:
        OUT.write_text(result)
    elif OUT.read_text() != result:
        raise SystemExit("Native record reach receipt differs from replay")
    print("Verified the allowed local and shared record support in all 36 interventions.")
