"""Test terminal-word flight records on the released Level 202 photon lead."""

import argparse
from collections import deque
import json
from math import cos, pi, sin, sqrt
from pathlib import Path

import numpy as np

from ...coupled.spin_test.archive import choices, random_words
from ...coupled.spin_test.native import NUMERIC_OFFSET, PROBABILITIES, SPIN_SHAPE
from ...experiments.neutral_current.native_preparation import TABLE_HASH
from ...level202_observer import file_hash
from .full_history_intervention import JOURNAL_COLUMNS, prepared_rows


HERE = Path(__file__).resolve().parent
V3 = HERE.parents[1]
FOOTPRINT = 4290827250
SOURCE, PARTNER, RECEIVER = 1430275750, 1430275929, 1430275751
REMOTE_GUIDE_PROBE = 1430275931


def require(condition, message):
    if not condition:
        raise ValueError(message)


def time_exposures(length, word):
    if word == 0:
        turn = 0
    elif word <= 24:
        turn = 1 if word % 2 else 11
    else:
        turn = 2
    first = 12 * (length + 1) + turn
    return first, first + 12 * length


def clock_bits(exposures, uniform):
    bits = 0
    for arm, ticks in enumerate(exposures):
        phase = (5 - sqrt(5)) / 2 * ticks * pi / 6
        for q, component in enumerate((cos(phase), sin(phase))):
            probability = 1 / 6 + component / (4 * sqrt(3))
            bits |= int(uniform(34 + 2 * arm + q) < probability) << (2 * arm + q)
    return bits


def sources_draws(seed, key):
    address = np.array([key], dtype=np.uint64)
    return (lambda stream: (int(random_words(seed, address, stream)[0]) >> 11) * 2**-53,
            lambda stream, bound: int(choices(seed, address, stream, bound)[0]))


def run(material, tables, collider_receipt):
    release = json.loads((V3 / 'runs/level202-r3000/level202-central.json').read_text())
    lead = json.loads(collider_receipt.read_text())['boards']['l202']
    require(lead['component'] == FOOTPRINT and lead['source_partner_receiver'] == [SOURCE, PARTNER, RECEIVER]
            and lead['fresh_probe_port'][0] == REMOTE_GUIDE_PROBE, 'Different LDC photon lead')
    pins = {name: release['inputs_sha256'][name] for name in
            ('keys.u64', 'rows.u8', 'reverse.u8', 'neighbors.u32', 'core-mask.u8')}
    for name, digest in pins.items():
        require(file_hash(material / name) == digest, f'Level 202 archive changed: {name}')
    require(file_hash(tables) == TABLE_HASH, 'Native detector calibration changed')
    blob = tables.read_bytes()
    lengths = blob[NUMERIC_OFFSET - 120 * 13:NUMERIC_OFFSET - 120 * 12]
    probs = np.frombuffer(blob, dtype='<f8', offset=NUMERIC_OFFSET,
                          count=PROBABILITIES).reshape(120, 157, 24, 2)
    spin = np.frombuffer(blob, dtype='<f8', offset=NUMERIC_OFFSET + 8 * PROBABILITIES).reshape(SPIN_SHAPE)
    n, seed = release['buffered_owners'], release['base_seed']
    keys = np.memmap(material / 'keys.u64', mode='r', dtype='<u8', shape=(n,))
    rows = np.memmap(material / 'rows.u8', mode='r', dtype='u1', shape=(n, 48))
    links = np.memmap(material / 'neighbors.u32', mode='r', dtype='<u4', shape=(n, 3))
    reverse = np.memmap(material / 'reverse.u8', mode='r', dtype='u1', shape=(n, 3))
    core = np.memmap(material / 'core-mask.u8', mode='r', dtype='u1', shape=(n,))

    def idx(key):
        i = int(keys.searchsorted(key))
        require(i < n and keys[i] == key and core[i] == rows[i, 47] == 1, f'Uncertified owner {key}')
        return i

    def across(i, slot):
        require(0 <= slot < 3 and (int(rows[i, 7]) >> slot) & 1, 'Slot not enrolled')
        j, back = int(links[i, slot]), int(reverse[i, slot])
        require(j < n and core[j] == rows[j, 47] == 1 and 0 <= back < 3 and links[j, back] == i
                and reverse[j, back] == slot and (int(rows[j, 7]) >> back) & 1, 'No reciprocal certified seam')
        return j, back

    s, p, r, f = map(idx, (SOURCE, PARTNER, RECEIVER, REMOTE_GUIDE_PROBE))
    source, partner, receiver = rows[s], rows[p], rows[r]
    require(source[2] == partner[2] == 2 and source[22] == 1 and partner[22] == 3,
            'Original active/untouched weak pair changed')
    require(across(s, int(source[3]))[0] == p and across(p, int(partner[3]))[0] == s,
            'Original pair lacks reciprocal primary seam')
    booked, slot = across(s, int(source[23]))
    require(booked == r and len({s, p, r, f}) == 4, 'Expected a distinct booked receiver and guide probe')

    # Search the full enrolled radius-three neighbourhood with the archive's own masks.
    hops = {s: 0}
    queue = deque([s])
    while queue:
        i = queue.popleft()
        if hops[i] == 3:
            continue
        for port in range(3):
            if (int(rows[i, 7]) >> port) & 1:
                j, _ = across(i, port)
                if j not in hops:
                    hops[j] = hops[i] + 1
                    queue.append(j)
    require(hops[f] >= 2, 'Fresh guide probe is not beyond the native booking')

    uniform, choice = sources_draws(seed, SOURCE)
    u, word, blade = map(int, source[[24, 29, 30]])
    a, b = choice(52, 3), choice(53, 3)
    own = [choice(54, 2), choice(56, 2)]
    equal_draws = [uniform(55), uniform(57)]
    require((word, blade) == (choice(32, 157), choice(33, 24)), 'Original settings did not replay')

    # Independent implementation of the three explicit terminal writes in
    # coupled_run.cpp::probe/acquire. There is no enqueue on a detector read.
    def formed(test_word):
        x, y, z = (record.copy() for record in (source, partner, receiver))
        x[29] = test_word
        exposure = time_exposures(lengths[u], test_word)
        x[33] = clock_bits(exposure, uniform)
        x[40:44] = list(b''.join(t.to_bytes(2, 'little') for t in exposure))
        x[34] = a + 4 * b
        for arm in range(2):
            equal = equal_draws[arm] < (1 + spin[u, test_word, a, b, arm]) / 2
            x[35 + arm] = own[arm] | ((own[arm] if equal else 1 - own[arm]) << 1)
        y[45:47] = [b, int(x[35]) // 2 + 2 * (int(x[36]) // 2)]
        z[37 + slot] = 16 | (own[0] << 1) | own[1]
        return x, y, z

    archived = formed(word)
    require(all(np.array_equal(x, y) for x, y in zip(archived, (source, partner, receiver))),
            'Formed control did not reproduce all 48 bytes at all three endpoints')
    idle = formed(0)
    par_changes, source_clock_changes, copy_changes = [], [], []
    for trial in range(1, 157):
        arm = formed(trial)
        require(all(np.array_equal(x[JOURNAL_COLUMNS], y[JOURNAL_COLUMNS]) for x, y in zip(arm, archived)),
                'Source-word swap changed an input to the journal')
        if not np.array_equal(arm[1], idle[1]):
            par_changes.append(trial)
        if not np.array_equal(arm[2], idle[2]):
            copy_changes.append(trial)
        if not np.array_equal(arm[0][[33, 40, 41, 42, 43]], idle[0][[33, 40, 41, 42, 43]]):
            source_clock_changes.append(trial)
    require(not copy_changes, 'The formed receiver distinguished a word')
    require(np.all((partner[[33, 40, 41, 42, 43]] == 255) & (receiver[[33, 40, 41, 42, 43]] == 255)),
            'New endpoint clock requires review')

    # Same-release held-stock positive control, using a different booked source.
    witness = json.loads((HERE / 'full-history-intervention.json').read_text())
    k0, k1 = witness['source_offset'], witness['booked_peer_offset']
    c0, c1 = idx(k0), idx(k1)
    held, peer = rows[c0], rows[c1]
    j, rev = across(c0, int(held[23]))
    require(held[2] == held[22] == 1 and j == c1, 'Positive control lost its booking')
    chart, t0, panel = map(int, held[[24, 29, 30]])
    draw, _ = sources_draws(seed, k0)
    uniforms = {k: draw(k) for k in (34, 35, 36, 37, 50, 51)}
    h0, h1 = prepared_rows(held, peer, rev, t0, panel, lengths[chart], probs[chart], uniforms)
    require(np.array_equal(h0, held) and np.array_equal(h1, peer), 'Held archive control changed')
    held_bytes = []
    for expected in witness['arms']:
        _, read = prepared_rows(held, peer, rev, expected['trial'], expected['analyzer'],
                                lengths[chart], probs[chart], uniforms)
        byte = int(read[37 + rev])
        require(byte == expected['booked_peer_copy'], 'Held positive control did not replay')
        held_bytes.append(byte)
    require(len(set(held_bytes)) == 2, 'The control cannot detect a word response')

    return {
        'schema': 'reciprocal-seam-v3.native-photon-flight-timing.v1',
        'scope': 'Original Level 202 formed pair behind the LDC electric modulation lead. Change only the terminal word on the same realized booking and detector draws. Compare all archived endpoint bytes, and distinguish a scheduled joint spin read from a clocked field arrival.',
        'footprint': FOOTPRINT,
        'original_active_source': SOURCE,
        'original_partner': PARTNER,
        'booked_receiver': RECEIVER,
        'source_partner_gateway_slots': [int(source[3]), int(partner[3])],
        'source_receiver_gateway_slots': [int(source[23]), slot],
        'source_receiver_material_mouths': source[25:27].tolist(),
        'archived_terminal_word': word,
        'archived_weak_axes': [a, b],
        'archived_booked_receiver_copy_and_idle_copy': [int(receiver[37 + slot]), int(idle[2][37 + slot])],
        'archived_source_exposures_only': list(time_exposures(lengths[u], word)),
        'original_partner_has_independent_reception_clock': False,
        'booked_receiver_has_independent_reception_clock': False,
        'nonidle_words_compared_with_idle': 156,
        'words_changing_original_partner_bits_in_matched_joint_replay': len(par_changes),
        'word_ids_changing_original_partner_bits_in_matched_joint_replay': par_changes,
        'words_changing_source_exposures_or_hand': len(source_clock_changes),
        'words_changing_booked_receiver_bytes': len(copy_changes),
        'ordinary_journal_inputs_unchanged_for_every_word': JOURNAL_COLUMNS,
        'enrolled_neighbour_counts_at_hops_1_2_3': [list(hops.values()).count(d) for d in (1, 2, 3)],
        'farther_guide_probe_offset_and_enrolled_hops': [REMOTE_GUIDE_PROBE, hops[f]],
        'changed_direct_terminal_records_beyond_one_hop_for_any_word': 0,
        'held_stock_positive_control': {'source': k0, 'booked_receiver': k1, 'changed_copy_bytes': held_bytes},
        'same_tag_carrier_free_arrival': None,
        'same_event_independent_reconstructed_distance': None,
        'speed_in_reconstructed_volume': None,
        'input_sha256': {**pins, 'native_response_table': TABLE_HASH,
                         'ldc_candidate_association': file_hash(collider_receipt)},
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('material', type=Path)
    parser.add_argument('tables', type=Path)
    parser.add_argument('collider_receipt', type=Path, help='LDC docs/LSS/data/received-current.json')
    parser.add_argument('--verify', type=Path, help='compare against a previously issued receipt')
    args = parser.parse_args()
    result = run(args.material, args.tables, args.collider_receipt)
    if args.verify:
        require(result == json.loads(args.verify.read_text()), 'Native flight receipt changed')
    else:
        print(json.dumps(result, indent=2))
