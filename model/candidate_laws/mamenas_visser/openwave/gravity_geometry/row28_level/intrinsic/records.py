"""Native repair marks, terminal records and a selectable finite service writer."""

import hashlib
import json
import math
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RER = HERE.parents[6]
sys.path.insert(0, str(RER))
from model.candidate_laws.mamenas_visser import candidate as law  # noqa: E402

ARCHIVE = Path(
    os.environ.get(
        "MV_ARCHIVE",
        "/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129",
    )
)
EDGES = np.asarray(law.LABELLING, dtype=np.int64)
BYTES = 9
WINDOW = 32768
LOG2 = math.log(2)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def entropy(p):
    return -(p * math.log(p) + (1 - p) * math.log1p(-p)) if 0 < p < 1 else 0.0


def material():
    first = np.full(4096, -1, dtype=int)
    second = np.full_like(first, -1)
    minimum = 30
    for word in range(1, 4095):
        bit = (word >> EDGES) & 1
        unlike = np.flatnonzero(bit[:, 0] != bit[:, 1])
        minimum = min(minimum, len(unlike))
        first[word], second[word] = unlike[:2]
        assert set(EDGES[unlike[0]]) - set(EDGES[unlike[1]])
        assert set(EDGES[unlike[1]]) - set(EDGES[unlike[0]])
    gamma = np.empty(30)
    identity_error = 0
    for i, e in enumerate(EDGES):
        edge = tuple(map(int, e))
        active = law.seam_kraus(edge, np.sqrt(2))
        quiet = law.seam_kraus(edge, 0.0)
        identity_error = max(
            identity_error, *(np.max(abs(k - p)) for k, p in zip(quiet, law.SECTORS))
        )
        gamma[i] = abs(active[0][0, 0] * active[1][3, 3])
    assert 0 < min(gamma) <= max(gamma) < 1 and identity_error == 0
    eligible = 4094 / 4096
    frequencies = np.bincount(first[1:-1], minlength=30) / 4096

    def average(f):
        return sum(float(w) * f(float(g)) for g, w in zip(gamma, frequencies))

    immediate = {}
    for m in [1, 2, 4, 8, 16]:

        def lookup(g):
            return -math.expm1(2 * m * math.log(g))

        immediate[m] = {
            "x_click_mutual_information_nats_per_cell": average(
                lambda g: entropy(lookup(g) / 2) - entropy(lookup(g)) / 2
            ),
            "unrestricted_Holevo_upper_nats_per_cell": average(
                lambda g: entropy((1 - g**m) / 2)
            ),
        }
    return first, {
        "equal_herald_words": 2,
        "eligible_words": 4094,
        "min_unlike_seams_on_eligible_word": minimum,
        "min_joint_overlap_all_30": min(gamma),
        "max_joint_overlap_all_30": max(gamma),
        "quiet_channel_max_matrix_error_vs_projectors": identity_error,
        "first_unlike_mark_entropy_nats_per_cell": eligible * LOG2,
        "first_unlike_seam_word_counts": (frequencies * 4096).astype(int).tolist(),
        "immediate_mark_measurement_by_copies_per_endpoint": immediate,
        "fixed_length_exact_M0_of_material_pair": 1,
    }


def archive_groups(k, first):
    total = 20 * 4**k
    path = ARCHIVE / f"L{k}.internal"
    assert path.stat().st_size == BYTES * total
    hasher = hashlib.sha256()
    if k == 6:
        cuts = [(0, total)]
    else:
        face = 4**k
        cuts = [(i * face + (face - WINDOW) // 2, WINDOW) for i in range(20)]
    blocks = []
    with path.open("rb") as f:
        for start, n in cuts:
            f.seek(BYTES * start)
            raw = f.read(BYTES * n)
            assert len(raw) == BYTES * n
            hasher.update(raw)
            blocks.append(np.frombuffer(raw, dtype=np.uint8).reshape(n, BYTES))
    raw = np.concatenate(blocks).astype(np.uint32)
    words = raw[:, 0] | raw[:, 1] << 8
    idx = first[words]
    valid = idx >= 0
    signs = sum(raw[:, k + 2] << (8 * k) for k in range(4))
    read = sum(raw[:, k + 6] << (8 * k) for k in range(3))
    assert (signs[~valid] == 0).all() and (read[~valid] == 0).all()
    words, signs, read, idx = [v[valid] for v in (words, signs, read, idx)]
    assert ((signs & ((1 << idx) - 1)) == 0).all()
    a, b = EDGES[idx].T
    src = (signs >> idx) & 1
    key = 2 * idx + ((words >> a) & 1)
    y = sum(
        ((read >> endpoint) & 1) << t
        for t, endpoint in enumerate((a, b, a + 12, b + 12))
    )
    stat = {
        "sampled_cells": len(raw),
        "eligible_cells": len(src),
        "active_marks": int(src.sum()),
        "active_fraction_on_eligible": float(src.mean()),
        "sample_sha256": hasher.hexdigest(),
    }
    return key, y, src, stat


def train(key, y, src):
    counts = np.bincount(2 * (16 * key + y) + src, minlength=60 * 16 * 2).reshape(
        60, 16, 2
    )
    return np.clip((counts[:, :, 1] + 1) / (counts.sum(axis=2) + 2), 0.02, 0.98)


def scores(p, key, y, src):
    guess = p[key, y]

    def score(bits):
        values = LOG2 + np.log(np.where(bits, guess, 1 - guess))
        return float(values.mean())

    shifted = src.copy()
    for k in np.unique(key):
        keep = key == k
        shifted[keep] = np.roll(src[keep], 1)
    return {
        "heldout_log_score_above_fair_nats_per_eligible": score(src),
        "within_class_cyclic_shift_score_nats": score(shifted),
        "threshold_accuracy_on_eligible": float(np.mean(src == (guess >= 0.5))),
        "Hoeffding_one_sided_99pct_margin_if_independent": math.log(49)
        * math.sqrt(math.log(100) / (2 * len(src))),
    }


def controlled(src, rng):
    # Fresh SWAP-sign banks at opposite protected sectors have exactly fair outcomes,
    # including after earlier identical or nonidentical rotations of either endpoint.
    shots = rng.integers(0, 2, (len(src), 8), dtype=np.uint8)
    out = {}
    for m in (1, 2, 4, 8):
        active = np.any(shots[:, :m], axis=1)
        # Each seam has one receiving endpoint absent from the other seam.
        rec_a = (~src.astype(bool)) & active
        rec_b = src.astype(bool) & active
        assert not np.any(rec_a & rec_b)
        decoded = np.select((rec_a, rec_b), (0, 1), default=-1)
        wrong = np.count_nonzero((decoded != -1) & (decoded != src))
        assert wrong == 0
        out[m] = {
            "erasures": int(np.count_nonzero(decoded == -1)),
            "wrong_nonerasures": int(wrong),
            "eligible": len(src),
            "exact_erasure_probability": 2.0**-m,
            "exact_fair_bit_information_nats_per_all_cells": (4094 / 4096)
            * (1 - 2.0**-m)
            * LOG2,
        }
    return out


def main():
    first, model = material()
    protocol = json.loads((ARCHIVE / "protocol.json").read_bytes())
    assert protocol["internal_seams"] == EDGES.tolist()
    manifest = json.loads((ARCHIVE / "manifest.json").read_bytes())
    assert (
        digest((ARCHIVE / "protocol.json").read_bytes())
        == manifest["files"]["protocol.json"]["sha256"]
    )
    assert digest((Path(law.__file__)).read_bytes()) == protocol["candidate_sha256"]
    rng = np.random.Generator(np.random.PCG64(28192026))
    all_data = {}
    p = None
    for level in (6, 12, 13):
        key, y, src, data = archive_groups(level, first)
        data["archive_whole_file_sha256_manifest"] = manifest["files"][
            f"L{level}.internal"
        ]["sha256"]
        if level == 6:
            assert data["sample_sha256"] == data["archive_whole_file_sha256_manifest"]
            p = train(key, y, src)
        else:
            data.update(scores(p, key, y, src))
            data["writer_replay_using_native_source_bits_and_fresh_sign_draws"] = (
                controlled(src, rng)
            )
        all_data[level] = data
    return {
        "law_sha256": protocol["candidate_sha256"],
        "protocol_sha256": digest((ARCHIVE / "protocol.json").read_bytes()),
        "manifest_sha256": digest((ARCHIVE / "manifest.json").read_bytes()),
        "model": model,
        "screens": all_data,
    }


def portable(z):
    if isinstance(z, dict):
        return {str(k): portable(v) for k, v in z.items()}
    if isinstance(z, list):
        return list(map(portable, z))
    if isinstance(z, (float, np.floating)):
        return float(f"{z:.11g}")
    if isinstance(z, np.integer):
        return int(z)
    return z


if __name__ == "__main__":
    result = portable(main())
    target = HERE / "records.json"
    if "--write" in sys.argv:
        target.write_text(json.dumps(result, indent=2) + "\n")
    assert result == json.loads(target.read_bytes()), "Receipt differs"
    print(json.dumps(result["model"], indent=2))
    for k, s in result["screens"].items():
        print(
            k,
            {
                key: value
                for key, value in s.items()
                if not isinstance(value, dict) and "sha256" not in key
            },
        )
