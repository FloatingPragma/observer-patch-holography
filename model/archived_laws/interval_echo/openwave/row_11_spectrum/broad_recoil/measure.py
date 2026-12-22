"""Run resumable, deadline-bounded Interval Echo recoil comparisons."""

import argparse
from hashlib import sha256
import inspect
import json
import multiprocessing as mp
import os
from pathlib import Path
import sys
from time import monotonic, sleep

from ..mass_blind_recoil import measure as detector
from ..mobile_bound import sector as native
from . import basis, search


LENGTHS = (15, 21, 31, 45, 63)
DRESSINGS = (1, 3, 5, 7, 9, 11, 13)
STRENGTHS = (8, 4)


def atomic(path, record):
    staged = path.with_name(f'.{path.name}.{os.getpid()}.tmp')
    staged.write_text(json.dumps(record, allow_nan=False, separators=(',', ':')) + '\n')
    staged.replace(path)


def name(task):
    length, defects, strength = task
    return f'L{length:02}-d{defects:02}-k{strength:02}'


def work(task, root, capacity, depth, deadline):
    path = root / f'{name(task)}.json'

    def checkpoint(row):
        atomic(path, row)

    try:
        search.compute(*task, capacity, depth, lambda: deadline - monotonic(), checkpoint)
    except Exception as error:
        atomic(root / 'errors' / path.name, dict(task=task, error=repr(error)))
        raise


def open_case(root, task):
    path = root / f'{name(task)}.json'
    if path.is_file():
        row = json.loads(path.read_text())
        if row['done']:
            return row
    return None


def update(root, planned, active, completed, failures, spent, terminal=False):
    cases = []
    for task, row in completed.items():
        cases.append(dict(
            record=f'{name(task)}.json', length=task[0], defects=task[1], strength=task[2],
            depth=row['depth'], solved_orbits=row['solved_orbits'],
            all_orbits=row['all_orbits'], complete_basis=row['complete_basis'],
            operator_enclosures_tight=row['operator_enclosures_tight'],
            positive_held_lines=sum(read['recoil'][0] > 0. for read in row['momenta'][1:]),
            negative_held_lines=sum(read['recoil'][1] < 0. for read in row['momenta'][1:]),
            held_momenta=len(row['momenta'])-1,
            both_clocks_resolved=sum(read['both_clocks_resolved'] for read in row['momenta'][1:]),
        ))
    atomic(root / 'progress.json', dict(
        terminal=terminal, elapsed_seconds=spent, planned=len(planned),
        completed=len(completed), retained_checkpoints=sum(
            (root / f'{name(task)}.json').is_file() for task in planned),
        active=list(map(name, active)), failures=list(map(name, failures)),
        cases=cases,
    ))


def provenance(tasks, max_vertices, depth):
    files = [Path(__file__), Path(search.__file__), Path(basis.__file__),
             Path(detector.__file__), Path(native.__file__), Path(inspect.getfile(native.LAW)),
             Path(inspect.getfile(inspect.unwrap(native.seam_data)))]
    geometry = native.prepare(1)
    return dict(
        law='registered Interval Echo ternary contacts, and contrast 4 control',
        domain='declared uniform periodic preparation with shuttered surroundings',
        physical_15_port_preparation=geometry,
        longer_ring_route='declared periodic guide, no strict level-202 route asserted',
        composition='odd alternating defect word with net load -1',
        tasks=[list(task) for task in tasks], max_vertices=max_vertices, max_depth=depth,
        count_seed=search.SEED, synthetic_starts=detector.SHOTS,
        numerical_energy_allowance=search.GUARD,
        clock_outcomes=detector.OUTCOMES,
        exposures=[2.**power for power in detector.POWERS],
        source_sha256={f'{p.parent.name}/{p.name}': sha256(p.read_bytes()).hexdigest()
                       for p in files},
    )


def run(options):
    start = monotonic()
    deadline = start + options.seconds
    root = options.output_dir.resolve()
    root.mkdir(parents=True, exist_ok=True)
    (root / 'errors').mkdir(exist_ok=True)
    planned = search.plan(options.lengths, options.dressings, options.strengths)
    if options.quick:
        planned = [(15, 1, 8), (15, 3, 8), (15, 5, 8), (21, 7, 4)]
    if not planned:
        raise ValueError('no task passes the analytic composition and binding constraints')
    manifest = provenance(planned, options.max_vertices, options.max_depth)
    path = root / 'manifest.json'
    if path.is_file() and json.loads(path.read_text()) != manifest:
        raise ValueError('output directory holds a different source or experiment plan')
    atomic(path, manifest)
    completed = {task: row for task in planned if (row := open_case(root, task))}
    queued = [task for task in planned if task not in completed]
    active, failures = {}, []
    update(root, planned, active, completed, failures, monotonic()-start)
    # Compile the kernels once before starting parallel workers. No large case
    # is evaluated by the parent, and Linux workers share the compiled pages.
    masks, _, _ = basis.decompose(5, 1, 1, 1)
    basis.columns(masks, 1, 5, 1)
    ctx = mp.get_context('fork' if sys.platform.startswith('linux') else 'spawn')
    try:
        while (queued or active) and monotonic() < deadline:
            while queued and len(active) < options.workers and monotonic() < deadline:
                task = queued.pop(0)
                pid = ctx.Process(target=work, args=(task, root, options.max_vertices,
                                                    options.max_depth, deadline))
                pid.start()
                active[task] = pid
            for task, pid in list(active.items()):
                if not pid.is_alive():
                    pid.join()
                    del active[task]
                    if not pid.exitcode:
                        row = open_case(root, task)
                        if row:
                            completed[task] = row
                    else:
                        failures.append(task)
            update(root, planned, active, completed, failures, monotonic()-start)
            if active:
                sleep(max(0., min(0.75, deadline - monotonic())))
    finally:
        for pid in active.values():
            if pid.is_alive():
                pid.terminate()
            pid.join()
        for task in active:
            if row := open_case(root, task):
                completed[task] = row
        update(root, planned, {}, completed, failures, monotonic()-start, terminal=True)
    print(f'{len(completed)}/{len(planned)} comparisons completed in {monotonic()-start:.1f}s', flush=True)
    return bool(failures)


def numbers(value):
    return tuple(int(x) for x in value.split(','))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--workers', type=int, default=4)
    parser.add_argument('--seconds', type=float, default=3300.)
    parser.add_argument('--lengths', type=numbers, default=LENGTHS)
    parser.add_argument('--dressings', type=numbers, default=DRESSINGS)
    parser.add_argument('--strengths', type=numbers, default=STRENGTHS, choices=(STRENGTHS, (8,), (4,)))
    parser.add_argument('--max-vertices', type=int, default=200_000)
    parser.add_argument('--max-depth', type=int, default=22)
    parser.add_argument('--quick', action='store_true')
    options = parser.parse_args()
    if options.seconds <= 0 or options.workers < 1 or options.max_vertices < 64 or options.max_depth < 1:
        parser.error('use a positive time limit, worker count and depth, with ≥64 vertices')
    return run(options)


if __name__ == '__main__':
    raise SystemExit(main())
