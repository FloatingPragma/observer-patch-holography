"""Execute v3 through every observer's seal under three paired native source interventions.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""
from hashlib import sha256
import subprocess
import numpy as np

from model.candidate_laws.reciprocal_seam.experiments.neutral_current.native_preparation import NativePreparation
from model.candidate_laws.reciprocal_seam.engine import native_inputs


def journals(runner, rows, exe, work):
    ports, loads = native_inputs(runner.graph, runner.reverse, rows)
    n = len(loads)
    peers = np.full((n, 3), -1, dtype='<i4')
    for owner, enrolled in enumerate(ports):
        for slot, other in enrolled:
            peers[owner, slot] = other
    peers.tofile(work / 'peers')
    np.asarray(loads, dtype='u1').tofile(work / 'loads')
    proc = subprocess.run([exe, str(n), work / 'peers', work / 'loads', work / 'journal'],
                          check=True, capture_output=True, text=True)
    commits, seals = map(int, proc.stdout.split())
    assert seals == n
    return np.fromfile(work / 'journal', dtype='<u2').reshape(n, n), commits


def measure(work, table, runs):
    runner = NativePreparation(work, table, release="20261201-coupled-v2")
    exe = work / 'scheduled'
    subprocess.run(['c++', '-std=c++17', '-O3', runs / 'scheduled.cpp', '-o', exe], check=True)
    with np.load(runs / f'level2-seed{runner.seed}.npz') as saved:
        expected = saved['first_receipts']
        if not np.array_equal(saved['primary_rows'], runner.untreated):
            raise ValueError('Baseline differs from the archived preparation')
    baseline, commits = journals(runner, runner.untreated, exe, work)
    if not np.array_equal(baseline, expected):
        raise ValueError('Scheduled baseline differs from the archived v3 history')
    active = np.flatnonzero(runner.untreated[:, 22] == 1)
    uncopied = active[(runner.untreated[active, 44] & 2) == 0]

    def compare(left, right):
        a, ca = journals(runner, left, exe, work)
        b, cb = journals(runner, right, exe, work)
        for history in (a, b):
            if not np.array_equal(history == 65535, baseline == 65535):
                raise ValueError('Reachable components differ between the paired preparations')
        changes = a != b
        return {
            'owners_with_changed_journals': int(changes.any(axis=1).sum()),
            'changed_receiver_origin_entries': int(changes.sum()),
            'changed_origin_columns': np.flatnonzero(changes.any(axis=0)).tolist(),
            'changed_seam_or_initial_receipt_bytes_0_to_13': int((left[:, :14] != right[:, :14]).sum()),
            'productive_updates': [ca, cb],
            'journal_digests': [sha256(h.tobytes()).hexdigest() for h in (a,b)],
        }, a, b

    sign_arms = [runner.run({int(i): (-1, -1, -1, sign) for i in uncopied}) for sign in (0, 1)]
    neutral, _, _ = compare(*sign_arms)
    neutral['booked_uncopied_sources'] = len(uncopied)
    neutral['source_reunions_flipped'] = int(np.sum((sign_arms[0][uncopied,44] >> 2)
                                                    != (sign_arms[1][uncopied,44] >> 2)))
    assert neutral['source_reunions_flipped'] == len(uncopied) > 0

    # Trial 0 is idle. Trial 1 is a positive turn at native port zero.
    # Apply these two settings to every acquired source, keeping each blade,
    # each held partner axis and all detector randomness fixed within a pair.
    pulses = [runner.run({int(i): (-1, trial, -1, -1) for i in active}) for trial in (0, 1)]
    pulse, _, _ = compare(*pulses)
    pulse['booked_sources'] = len(active)
    pulse['held_or_formed_source_bits_changed'] = int(np.sum(np.any(pulses[0][active,31:33]
                                                  != pulses[1][active,31:33], axis=1)
                                      | np.any(pulses[0][active,35:37] != pulses[1][active,35:37], axis=1)))
    pulse['owners_with_changed_receiver_copies'] = int(np.sum(np.any(pulses[0][:,37:40]
                                                              != pulses[1][:,37:40], axis=1)))
    assert neutral['owners_with_changed_journals'] == pulse['owners_with_changed_journals'] == 0
    assert pulse['held_or_formed_source_bits_changed'] > 0
    # Paired source preparation from the original material intervention.
    paired = [runner.run({8: (x,-1,-1,-1), 20: (2-x,-1,-1,-1)}) for x in (2,0)]
    sharp, a, b = compare(*paired)
    sharp['owner_13_settled_load'] = [int(rows[13,1]) for rows in paired]
    sharp['owner_13_weak_pair_partner'] = [int(runner.graph[13, rows[13,3]]) if rows[13,2]==2
                                           else None for rows in paired]
    sharp['owner_13_home_journal_values'] = [int((h[13,13] >> 2)&3) for h in (a,b)]
    sharp['receiver_13_record_of_sources'] = {str(i): [
        {'version': int(word >> 4), 'load': int((word >> 2)&3), 'slot': int(word&3)}
        for word in (a[13,i],b[13,i])] for i in (8,20)}
    assert sharp['changed_origin_columns'] == [8,20]
    assert sharp['owner_13_weak_pair_partner'] == [10,None]
    return {'level':2, 'seed':runner.seed, 'owners':len(baseline), 'native_rows_sha256':runner.untreated_hash,
            'baseline_journal_sha256':sha256(baseline.tobytes()).hexdigest(),
            'completed_entries_per_arm':int(np.sum(baseline != 65535)),
            'local_productive_updates_baseline':commits, 'sign_flip_on_all_uncopied_collars':neutral,
            'idle_vs_positive_port_zero_at_all_booked_sources':pulse,
            'swap_double_and_vacancy_at_owners_8_and_20':sharp}
