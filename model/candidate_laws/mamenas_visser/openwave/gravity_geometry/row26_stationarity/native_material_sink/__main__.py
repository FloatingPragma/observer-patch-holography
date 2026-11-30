"""Test complete native rotor-work readings on the archived formation cuts."""

import argparse
from collections import defaultdict
import gzip
import json
from pathlib import Path

import numpy as np

from ....observer_atlas.smart_batch.records import counts, digest, radius
from ..controller_word_refresh import __main__ as archived
from ..native_refresh_work import __main__ as original
from ..ranged_strain_work import __main__ as fixture

HERE = Path(__file__).parent
OUT = HERE / "records.json.gz"
SIM = original.formation
PORTS = np.arange(12)
BITS = 1 << PORTS
SEEDS = (2797021, 2797043)
SHOTS = 2**25
EPS = 5e-11
RUNGS = np.arange(3)


def catalogue():
    refs = [original.references(np.full(12, sector)) for sector in (0, 1)]
    frames = np.array([[entry[2] for entry in block] for block in refs])
    return refs, frames


def appointments(cfg, addresses):
    certified = SIM.certified_gateways(cfg, 202)
    resident = {address: i for i, address in enumerate(addresses)}
    acts = defaultdict(list)
    pairs = defaultdict(list)
    for i, a in enumerate(addresses):
        local = certified(a)
        assert len(set(local)) == 3
        for slot, p in enumerate(local):
            b, other_slot = SIM.peer(cfg, 202, a, slot)
            assert SIM.peer(cfg, 202, b, other_slot) == (a, slot)
            q = certified(b)[other_slot]
            edge = (p, q) if a < b else (q, p)
            acts[edge, p, slot].append(i)
            if b in resident and a < b:
                pairs[slot].append((i, p, resident[b], q, other_slot))
    return acts, pairs


def spectrum(material, rows, port, sectors, frames):
    selected = material[rows, port].reshape(-1, 2, 3)
    n = np.arange(len(rows))
    side = sectors[rows, port]
    vector = selected[n, side]
    readings = np.einsum("nkj,nk->nj", frames[side, port].conj(), vector)
    probability = abs(readings)**2
    np.testing.assert_allclose(probability.sum(axis=1), 1, atol=EPS, rtol=0)
    return probability


def masks_for(p, draws):
    negative = draws < p[:, None]
    return np.packbits(negative, axis=1, bitorder="little")[:, 0]


def replay(cfg, owners, words, banks, readers, frames):
    draw = SIM.wide_draws(202)
    expected = SIM.source_words(202, owners, "native")
    np.testing.assert_array_equal(words, expected)
    sectors = (words[:, None] & BITS) != 0
    material = np.where(sectors[..., None], SIM.Y, SIM.X).astype(complex)
    # Integer sector indexes keep exactly one 3-line reference per port.
    sectors = sectors.astype(int)
    shape = banks.shape
    all_rows = np.arange(len(owners))
    acts, reciprocal = appointments(cfg, owners)
    paired = 0
    samples = {}
    total_spectra = 0
    changed = 0
    greatest_tv = 0.0
    greatest_signed = 0.0
    count_table = np.array([n.bit_count() for n in range(256)])

    def turn(edge, port, rows, count):
        nonlocal total_spectra, changed, greatest_tv, greatest_signed
        before = spectrum(material, rows, port, sectors, frames)
        for n in np.unique(count):
            chosen = rows[count == n]
            material[chosen, port] = material[chosen, port] @ SIM.rotation(*edge, int(n)).T
        after = spectrum(material, rows, port, sectors, frames)
        signed = abs(np.r_[before[:, 2] - before[:, 0], after[:, 2] - after[:, 0]])
        greatest_signed = max(greatest_signed, float(signed.max()))
        tv = abs(before - after).sum(axis=1) / 2
        greatest_tv = max(greatest_tv, float(tv.max()))
        changed += int(np.count_nonzero(tv > 1e-9))
        total_spectra += 2 * len(before)

    for t, (tape, expected_clicks) in enumerate(zip(banks, readers, strict=True)):
        if t == len(banks) - 1:
            samples["before"] = [spectrum(
                material, all_rows[:1], p, sectors, frames
            )[0].tolist() for p in PORTS]
        order = range(30) if t % 2 == 0 else range(29, -1, -1)
        for j in order:
            p, q = SIM.mv.LABELLING[j]
            overlap = np.einsum("ij,ij->i", material[:, p].conj(), material[:, q])
            prob = np.clip((1 - abs(overlap)**2) / 2, 0, 1)
            expected = masks_for(prob, draw(t, SIM.INTERNAL, j, owners, SIM.SHOTS))
            np.testing.assert_array_equal(expected, tape[:, j])
            for port in (p, q):
                turn((p, q), port, all_rows, count_table[expected])
        for slot, group in reciprocal.items():
            a, p, b, q, other = np.array(group).T
            overlap = np.einsum("ij,ij->i", material[a, p].conj(), material[b, q])
            prob = np.clip((1 - abs(overlap)**2) / 2, 0, 1)
            left_owners = tuple(owners[i] for i in a)
            signed = masks_for(prob, draw(t, SIM.EXTERNAL, slot, left_owners, SIM.SHOTS))
            np.testing.assert_array_equal(signed, tape[a, 30+slot])
            np.testing.assert_array_equal(signed, tape[b, 30+other])
            paired += len(signed)
        for (edge, port, slot), indexes in acts.items():
            rows = np.array(indexes)
            turn(edge, port, rows, count_table[tape[rows, 30+slot]])
        optical = np.clip(1 - np.sum(abs(material[:, :, [0, 3]])**2, axis=2), 0, 1)
        counters = draw(t, SIM.READER, 0, owners, 24).reshape(-1, 2, 12)
        np.testing.assert_array_equal((counters < optical[:, None, :]) @ BITS, expected_clicks)
        if t == len(banks) - 1:
            samples["after"] = [spectrum(
                material, all_rows[:1], p, sectors, frames
            )[0].tolist() for p in PORTS]
    assert greatest_signed < EPS and greatest_tv > 0.1
    assert max(abs(material.imag.ravel())) < EPS
    numbers = {
        "owners": len(owners),
        "sweeps": shape[0],
        "independent_internal_bits": int(shape[0] * shape[1] * 240),
        "authenticated_reciprocal_gateway_words": paired,
        "exterior_gateway_words_used_without_peer": int(shape[0] * shape[1] * 3 - 2 * paired),
        "reproduced_detector_bits": int(readers.size * 12),
        "local_before_and_after_rotor_reads": total_spectra,
        "local_turns_changing_population": changed,
        "greatest_population_change_tv": round(greatest_tv, 10),
        "maximum_outer_weight_difference": round(greatest_signed, 14),
        "sample_owner": str(owners[0]),
        "sample_sector_word": int(words[0]),
    }
    return numbers, samples, sectors[0]


def sample_detectors(refs, wide, centre):
    result = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        detected = {}
        for label, (_, sounds, sectors) in (("centre", centre), ("wide", wide)):
            gaps = [fixture.phase_read(rng, refs[q][p][1]) for p, q in enumerate(sectors)]
            reads = {}
            for status, book in sounds.items():
                values = []
                for p in PORTS:
                    law = np.array(book[p])
                    law /= law.sum()
                    read = counts(rng, law, SHOTS)
                    average = float(read @ (RUNGS - 1) / SHOTS)
                    allowance = radius(SHOTS, width=2)
                    assert abs(average) <= allowance
                    values.append({
                        "counts": read.tolist(),
                        "predicted": np.round(law, 12).tolist(),
                        "mean_relative_rung": [average-allowance, average+allowance],
                    })
                reads[status] = values
            if label == "centre":
                # A commuting two-level store pays one rung on either
                # supported adjacent raising transition and keeps every miss.
                initial = np.array(sounds["after"][10])
                law = np.zeros((3, 2))
                law[:, 1] = initial
                for r in (0, 1):
                    law[r, 1], law[r+1, 0] = law[r+1, 0], law[r, 1]
                rung, supply = np.indices(law.shape)
                assert abs(float((law * (rung + supply)).sum()) - (1 + initial @ RUNGS)) < EPS
                heat_counts = counts(rng, law, SHOTS)
                gain = int(heat_counts[:, 0].sum()) / SHOTS
                assert gain - radius(SHOTS) > 0.01
                coverage = [gain-radius(SHOTS), gain+radius(SHOTS)]
                reads["planted_one_gap"] = {
                    "counts_by_rung_and_remaining_supply": heat_counts.tolist(),
                    "mean_work_into_material": (gaps[10][1] * fixture.Band(*coverage)).pair(),
                }
            detected[label] = {"independent_gaps": [
                {"counts": raw, "interval": interval.pair()} for raw, interval in gaps
            ], "spectra": reads}
        result.append({"seed": seed, "panels": detected})
    return result


def acquire():
    conf = SIM.read_protocol(original.PROTOCOL)
    refs, frames = catalogue()
    published = {
        name: reference for reference, name in (
            line.split() for line in original.CENTER.with_name("archive.sha256").read_text().splitlines()
        )
    }
    for f in (original.CENTER, original.CLOCK):
        assert digest(f) == published[f.name]
    document = json.loads(original.CENTER.read_bytes())
    owner, = document["owners"]
    history = owner["history"]
    center_id = owner["owner"]
    center_tape = np.array([r["sign_banks"] for r in history], dtype=np.uint8)[:, None, :]
    center_read = np.array([(r["click_word_A"], r["click_word_B"]) for r in history])[:, None, :]
    center = replay(conf, (int(center_id),), np.array([owner["sector_word"]]),
                    center_tape, center_read, frames)
    with np.load(archived.WIDE, allow_pickle=False) as wide:
        addresses = tuple(map(int, wide["owners"]))
        i = addresses.index(int(center_id))
        data = wide["sign_banks"], wide["click_words"]
        for a, b in zip((center_tape, center_read), data, strict=True):
            np.testing.assert_array_equal(a[:len(b), 0], b[:, i])
        vicinity = replay(conf, addresses, wide["words"], *data, frames)
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "centre_sha256": digest(original.CENTER),
        "wide_sha256": digest(archived.WIDE),
        "native_python_sha256": digest(Path(SIM.__file__)),
        "native_cpu_sha256": digest(Path(SIM.__file__).parent / "lss202_cpu/kernel.cpp"),
        "basis_reference_slots_by_sector": [[a[0] for a in rows] for rows in refs],
        "centre": center[0],
        "wide": vicinity[0],
        "detector_trials_per_bank": SHOTS,
        "independent_detectors": sample_detectors(refs, vicinity, center),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = (json.dumps(acquire(), sort_keys=True, separators=(",", ":")) + "\n").encode()
    if args.write:
        OUT.write_bytes(gzip.compress(data, mtime=0))
    elif data != gzip.decompress(OUT.read_bytes()):
        raise SystemExit("The native material sink receipt differs")
    print("Verified complete archived rotor spectra and the independent positive-work control.")


if __name__ == "__main__":
    main()
