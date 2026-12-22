"""Check the local centre-flux rule on protected words and archived SWAP counts."""

from itertools import product
import gzip
import json
from math import comb

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ..archive_colour_families import measure as archive
from .collective_readout import recorded_owners


def oriented_cell():
    coords, _ = law.port_vectors()
    faces = np.array(archive.FACES)
    seams = np.array(law.LABELLING)
    indices = {tuple(e): i for i, e in enumerate(seams)}
    incidence = np.zeros((20, 30), dtype=int)
    for i, (a, b, c) in enumerate(faces):
        if np.linalg.det(coords[[a, b, c]]) < 0:
            b, c = c, b
        for p, q in ((a, b), (b, c), (c, a)):
            incidence[i, indices[tuple(sorted((p, q)))]] = 1 if p < q else -1
    np.testing.assert_array_equal(incidence.sum(axis=0), np.zeros(30))
    np.testing.assert_array_equal(abs(incidence).sum(axis=0), np.full(30, 2))
    return faces, seams, incidence


def protected_flux(faces, seams, incidence):
    shapes = json.loads((archive.RUN.parent / "protected-shapes.json").read_bytes())
    assert shapes["distinct_addressed_words"] == 4096
    words = (np.arange(4096)[:, None] >> np.arange(12)) & 1
    marks = words[:, faces].sum(axis=2)
    hist = np.column_stack([(marks == n).sum(axis=1) for n in range(4)])
    decoders = [rule for rule in product(range(6), repeat=4)
                if np.all((hist @ rule) % 6 == 0)]
    for a, b, c, d in decoders:
        assert a == b and c == d and a in (0, 3) and d in (0, 3)
        # Every surviving face read is the curl of this shared signed seam read.
        links = a + (d-a) * words[:, seams].prod(axis=2)
        np.testing.assert_array_equal((links @ incidence.T) % 6, np.take([a, b, c, d], marks))
    assert len(decoders) == 4

    receipt = json.loads(gzip.decompress(archive.RECEIPT.read_bytes()))
    source = receipt["source"]
    assert (shapes["source"], shapes["etag"], shapes["words_sha256"]) == (
        source["uri"], source["etag"], source["word_sha256"])
    census = receipt["census"]
    by_marks = [sum(count for key, count in census["triangular_faces"].items()
                    if key.count("1") == n) for n in range(4)]
    # Check the count independently using rotation-orbit representatives and weights.
    weighted = sum(shape["owners"] * hist[int(shape["word"][::-1], 2)]
                   for shape in shapes["shapes"])
    np.testing.assert_array_equal(weighted, by_marks)
    anchor_populations = {n: sum(s["owners"] for s in shapes["shapes"] if s["marks"] == n)
                          for n in (0, 1, 11, 12)}
    assert all(anchor_populations.values()) and sum(by_marks) == 20 * census["owners"]
    return {"owners": census["owners"], "anchor_populations_by_marks": anchor_populations,
            "addressed_words": len(words), "tested_decoders": 6**4, "closed_decoders": decoders,
            "majority_zero_faces": sum(by_marks[:2]), "majority_order_two_faces": sum(by_marks[2:])}


def signed_count_flux(faces, seams, incidence):
    popcount = np.array([x.bit_count() for x in range(256)])
    residue_counts = np.zeros(3, dtype=int)
    changed = mixed_pairs = unmixed_dates = 0
    witness = None
    complete_byte_witness = None
    complete_byte_faces = 0
    for owner in recorded_owners():
        bits = (owner["sector_word"] >> np.arange(12)) & 1
        marks = bits[faces].sum(axis=1)
        mixed = (marks == 1) | (marks == 2)
        masks = np.frombuffer(bytes.fromhex(owner["banks_hex"]), dtype="u1").reshape(1000, 33)
        direction = bits[seams[:, 1]] - bits[seams[:, 0]]
        link = popcount[masks[:, :30]] * direction
        flux = (link @ incidence.T) % 3
        assert np.all(flux.sum(axis=1) % 3 == 0) and np.all(flux[:, ~mixed] == 0)
        residues = flux[:, mixed]
        residue_counts += np.bincount(residues.ravel(), minlength=3)
        changed += int(np.count_nonzero(residues[1:] != residues[:-1]))
        mixed_pairs += residues[:-1].size
        unmixed_dates += flux[:, ~mixed].size
        for face_index in np.flatnonzero(mixed):
            signed = incidence[face_index] * direction
            pos, = np.flatnonzero(signed == 1)
            neg, = np.flatnonzero(signed == -1)
            u, v = masks[:, pos], masks[:, neg]
            # A repeated byte on the two crossings forces any stable flux to zero.
            # Each other date then forces equal outputs at its two byte values.
            # Connectivity certifies this for every function on 256 values at once.
            adjacency = [set() for _ in range(256)]
            for a, b in zip(u.tolist(), v.tolist(), strict=True):
                adjacency[a].add(b)
                adjacency[b].add(a)
            reached = {0}
            frontier = [0]
            while frontier:
                new = adjacency[frontier.pop()] - reached
                reached.update(new)
                frontier.extend(new)
            equal_dates = np.flatnonzero(u == v)
            if len(reached) == 256 and equal_dates.size:
                complete_byte_faces += 1
                if complete_byte_witness is None:
                    date = int(equal_dates[0])
                    complete_byte_witness = {"row": owner["reported_row"], "ports": faces[face_index].tolist(),
                                             "equal_byte_sweep": date+1, "equal_byte_value": int(u[date]),
                                             "connected_bytes": len(reached)}
        if witness is None:
            sweeps, panels = np.nonzero((flux[:-1] != 0) & (flux[1:] != flux[:-1]))
            i, j = int(sweeps[0]), int(panels[0])
            witness = {"row": owner["reported_row"], "ports": faces[j].tolist(),
                       "sweeps": [i+1, i+2], "readings": flux[i:i+2, j].tolist()}
    # Each mixed triangle has two oppositely oriented unlike-sector seams.
    # On the registered sharp product stocks each uses eight fair SWAP signs.
    null_counts = [sum(comb(8, i) * comb(8, j) for i in range(9) for j in range(9)
                       if (i-j) % 3 == residue) for residue in range(3)]
    assert complete_byte_faces > 0
    return {"mixed_face_dates_by_residue": residue_counts.tolist(),
            "unmixed_face_dates": unmixed_dates, "mixed_adjacent_date_pairs": mixed_pairs,
            "residue_changes": changed, "example": witness,
            "fair_bank_single_face_numerators": null_counts, "denominator": 2**16,
            "complete_byte_faces": complete_byte_faces, "complete_byte_witness": complete_byte_witness}


if __name__ == "__main__":
    geometry = oriented_cell()
    print(json.dumps({"protected_labels": protected_flux(*geometry),
                      "signed_banks": signed_count_flux(*geometry)}, indent=2))
