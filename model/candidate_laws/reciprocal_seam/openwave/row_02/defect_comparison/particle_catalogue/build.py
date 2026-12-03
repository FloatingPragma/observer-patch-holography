"""Build the indexed observer catalogue from pinned archives and finite screen assays."""
import argparse
import csv
import gzip
import json
import math
import os
import sqlite3
import struct
import sys
import tempfile
from itertools import islice
from pathlib import Path

HERE = Path(__file__).resolve().parent
RECORDS = HERE.parent
if __package__:
    from ..catalogue import CATALOGUE_SHA, FAMILIES, catalogue_inputs, fetch_checked, sha256
    from .screen_geometry import CHART_DEPTH, screen_coordinates
else:
    sys.path.insert(0, str(RECORDS))
    from catalogue import CATALOGUE_SHA, FAMILIES, catalogue_inputs, fetch_checked, sha256
    from screen_geometry import CHART_DEPTH, screen_coordinates

BOARDS = ('l13', 'l202')
PROPERTY_COLUMNS = (
    'component_id', 'shape', 'edges', 'faces', 'nonzero_faces', 'curl_sum', 'absolute_curl_half',
    'squared_curl_half', 'third_receipts', 'lower_z', 'upper_z', 'group', 'archived_code_q',
    'matched_meter_preparation', 'meter_lower_Q', 'meter_lower_95_low', 'meter_lower_95_high',
    'meter_upper_Q', 'meter_upper_95_low', 'meter_upper_95_high', 'weak_angular_assay',
    'physical_spin', 'code_colour_on_weak_half', 'colour_meter', 'triplet_upper_lower_branch',
    'triplet_upper_upper_branch', 'physical_colour', 'candidate_interpretation',
)
WORK_COLUMNS = (
    'positive_marked_seams', 'site_work_gaps', 'bond_work_half_gaps',
    'endpoint_load_entropy_change_nats', 'ordered_seam_load_entropy_change_nats', 'empirical_signed_entropy_nats',
)


def check(condition, message):
    if not condition:
        raise ValueError(message)


def provenance(db, path, source, expected=None):
    digest = sha256(path)
    check(expected is None or digest == expected, f'Digest mismatch: {path.name}')
    previous = db.execute('SELECT source, sha256 FROM provenance WHERE name=?', (path.name,)).fetchone()
    if previous is None:
        db.execute('INSERT INTO provenance VALUES (?,?,?)', (path.name, source, digest))
    else:
        check(previous == (source, digest), f'Conflicting provenance: {path.name}')


def local_json(db, name):
    path = RECORDS / name
    provenance(db, path, '../' + name)
    return json.loads(path.read_bytes())


def insert_rows(db, table, columns, rows):
    sql = f'INSERT INTO {table} ({",".join(columns)}) VALUES ({",".join("?" for _ in columns)})'
    db.executemany(sql, rows)


def import_csv(db, table, path, board=None, extra_columns=(), extra_values=None):
    with gzip.open(path, 'rt', newline='') as f:
        reader = csv.reader(f)
        header = next(reader)
        table_fields = {r[1] for r in db.execute(f'PRAGMA table_info({table})')}
        columns = ['board', *header] if board else header
        columns.extend(extra_columns)
        check(set(columns) == table_fields and len(columns) == len(table_fields),
              f'Unexpected {path.name} columns: {columns}')
        def rows():
            joined = ((row, ()) for row in reader) if extra_values is None else zip(reader, extra_values, strict=True)
            for row, extra in joined:
                values = [value if value else None for value in row]
                values.extend(extra)
                yield [board, *values] if board else values
        insert_rows(db, table, columns, rows())


def footprints(db, board, props, work, index, bits):
    with gzip.open(index, 'rt', newline='') as f:
        class_ids = {int(row['component_id']): int(row['signed_shape_class_id'])
                     for row in csv.DictReader(f) if row['board'] == board}
    cols = ['board', *['readout_group' if col == 'group' else col for col in PROPERTY_COLUMNS],
            *WORK_COLUMNS, 'class_id', 'information_bits', 'anchor_offset', 'x', 'y', 'z']
    with gzip.open(props, 'rt', newline='') as f, gzip.open(work, 'rt', newline='') as g:
        prop_reader, work_reader = csv.DictReader(f), csv.DictReader(g)
        check(tuple(prop_reader.fieldnames) == PROPERTY_COLUMNS, 'Property schema changed')
        shared = ('component_id', 'shape', 'edges', 'third_receipts', 'lower_z', 'upper_z')
        pairs = zip(prop_reader, work_reader, strict=True)
        while batch := list(islice(pairs, 8192)):
            ids = [int(prop['component_id']) for prop, _ in batch]
            # The release defines its component key as the minimum lower-end dart.
            offsets = [component_id // 3 for component_id in ids]
            coordinates = screen_coordinates(board, offsets)
            def rows():
                for (prop, weight), cid, anchor, chart in zip(batch, ids, offsets, coordinates, strict=True):
                    check(all(prop[col] == weight[col] for col in shared), f'Work/geometry differ: {board} {cid}')
                    cls = class_ids.pop(cid)
                    yield (board, *(prop[col] or None for col in PROPERTY_COLUMNS),
                           *(weight[col] or None for col in WORK_COLUMNS), cls, bits[cls], anchor,
                           *map(int, chart))
            insert_rows(db, 'footprints', cols, rows())
    check(not class_ids, f'Class index has unmatched {board} rows')


def board_records(db, board, cache, shape_data, shape_index):
    props, seam, _ = catalogue_inputs(cache, board)
    manifest = json.loads((cache / 'catalogue.json').read_bytes())
    provenance(db, cache / 'catalogue.json', FAMILIES + 'catalogue.json', CATALOGUE_SHA)
    files = manifest['files']
    rec_name = f'{board}-receipts.csv.gz'
    recs = fetch_checked(cache / rec_name, files[rec_name]['url'], files[rec_name]['sha256'])
    for path in (props, seam, recs):
        entry = files[path.name]
        provenance(db, path, entry['url'], entry['sha256'])
    summary_name = 'l13-summary.json' if board == 'l13' else 'l202-work-entropy.json'
    summary = local_json(db, summary_name)
    work = RECORDS / f'{board}-work-entropy.csv.gz'
    provenance(db, work, '../'+work.name, summary['sha256_of_per_footprint_csv_gz'])
    n = summary['footprints']
    fields = manifest['field_dictionary']
    address_base = int(fields['addresses'][board+'_address_base'])
    check(address_base % (4 ** CHART_DEPTH[board]) == 0, f'{board} chart ancestor is misaligned')
    db.execute('INSERT INTO boards VALUES (?,?,?,?,?,?,?,?,?)', (
        board, int(board[1:]), fields['addresses'][board+'_address_base'], fields['boards'][board],
        summary.get('trimmed_reporting_owners', summary.get('reporting_core_owners')),
        summary.get('excluded_truncated_footprints', summary.get('boundary_truncated_excluded')),
        n, summary['marked_seams'], files[rec_name]['rows']))
    bits = {}
    for cls in shape_data['classes']:
        if board in cls['boards']:
            count = cls['boards'][board]['footprints']
            bits[cls['class_id']] = -math.log2(count / n)
            db.execute('INSERT INTO class_counts VALUES (?,?,?,?)', (board, cls['class_id'], count, bits[cls['class_id']]))
    footprints(db, board, props, work, shape_index, bits)
    seam_summary_path = HERE/'seam-readings.json'
    provenance(db, seam_summary_path, seam_summary_path.name)
    ledger = json.loads(seam_summary_path.read_bytes())['boards'][board]
    check(ledger['seams_sha256'] == files[seam.name]['sha256'], 'Weight ledger uses another seam order')
    measurements = HERE/(board+'-seam-readings.bin.gz')
    provenance(db, measurements, measurements.name, ledger['table_sha256'])
    with gzip.open(measurements, 'rb') as packed:
        values = struct.iter_unpack('<HBBB', packed.read())
    cols = ('formation_rank', 'bond_work_half_gaps', 'first_later_quiet_contacts', 'second_later_quiet_contacts')
    import_csv(db, 'seams', seam, board, cols, values)
    # UNION removes repeat references to a shared face. A contradictory reading fails the primary key.
    db.execute("""
        INSERT INTO faces
        SELECT board, component_id, left_face_id, left_curl FROM seams WHERE board=?
        UNION SELECT board, component_id, right_face_id, right_curl FROM seams WHERE board=?
    """, (board, board))
    import_csv(db, 'deliveries', recs, board)


def named_source_records(db):
    traces = local_json(db, 'screen-traces.json')
    inverses = local_json(db, 'inverse-transport.json')
    inverse_index = {(r['board'], r['component_id'], r['source_partner_receiver_offsets'][2]): r
                     for r in inverses['sources']}
    for r in traces['cases']:
        key = (r['board'], r['component_id'], r['booked_receiver_offset'])
        inv = inverse_index.pop(key)
        check(r['forming_pair_offsets'] == inv['source_partner_receiver_offsets'][:2], 'Trace enrollment mismatch')
        db.execute('INSERT INTO metered_sources VALUES(?,?,?,?,?)', (*key, r['formation_rank'], json.dumps(inv)))
        for contact in r['ordinary_contacts_after_formation']:
            collar = contact['staged_collar']
            db.execute('INSERT INTO subsequent_contacts VALUES(?,?,?,?,?,?,?,?,?,?,?,?)',
                       (*key, contact['end'], contact['rank'], contact['peer'], *contact['incoming_loads'],
                        collar['strict_guard'], collar['staged_coin_entropy_bits'],
                        *contact['site_work_and_bond_work_in_gaps_at_return']))
    check(not inverse_index, 'Missing matched source trace')


def topology_records(db):
    table = HERE / 'transport-topology.csv.gz'
    summary_file = HERE / 'transport-topology.json'
    summary = json.loads(summary_file.read_bytes())
    provenance(db, summary_file, summary_file.name)
    provenance(db, table, table.name, summary['table_sha256'])
    import_csv(db, 'transport', table)
    db.execute("""
        UPDATE footprints SET tested_deliveries = (
            SELECT count(*) FROM transport AS t WHERE t.board=footprints.board
              AND t.component_id=footprints.component_id AND t.covered_faces=3
        ) WHERE third_receipts>0
    """)
    db.execute("""UPDATE footprints SET topology_status =
        CASE WHEN tested_deliveries>0 THEN 'screen_compared' ELSE 'coverage_partial' END
        WHERE third_receipts>0""")


def formed_inventory(db):
    summary_file = HERE/'formed-inventory.json'
    provenance(db, summary_file, summary_file.name)
    evidence = json.loads(summary_file.read_bytes())
    for table, filename in (('seam_dispositions', 'seam-dispositions.csv.gz'),
                            ('unlinked_formed_halves', 'unlinked-formed-halves.csv.gz'),
                            ('supplemental_contours', 'supplemental-third-contours.csv.gz')):
        path = HERE/filename
        provenance(db, path, filename, evidence['tables_sha256'][filename])
        if table != 'unlinked_formed_halves':
            import_csv(db, table, path)
            continue
        # This finite boundary remainder has a measured native station, even where its component is truncated.
        with gzip.open(path, 'rt', newline='') as records:
            reader = csv.DictReader(records)
            for batch in iter(lambda: list(islice(reader, 8192)), []):
                for board in BOARDS:
                    group = [r for r in batch if r['board'] == board]
                    coords = screen_coordinates(board, [int(r['station_offset']) for r in group])
                    for r, xyz in zip(group, coords, strict=True):
                        r.update(zip(('x', 'y', 'z'), map(int, xyz), strict=True))
                    if group:
                        columns = list(group[0])
                        check(set(columns) == {r[1] for r in db.execute('PRAGMA table_info(unlinked_formed_halves)')},
                              'Unexpected boundary inventory columns')
                        insert_rows(db, table, columns,
                                    (tuple(r[c] if r[c] != '' else None for c in columns) for r in group))
                check(all(r['board'] in BOARDS for r in batch), 'Unknown board in the boundary inventory')


def verify(db):
    inventory = json.loads((HERE/'formed-inventory.json').read_bytes())
    for board, n, m, r in db.execute('SELECT board,expected_footprints,expected_seams,expected_receipts FROM boards'):
        for table, expected in [('footprints',n), ('seams',m), ('seam_dispositions',m), ('deliveries',r), ('transport',r)]:
            actual = db.execute(f'SELECT count(*) FROM {table} WHERE board=?', (board,)).fetchone()[0]
            check(actual == expected, f'{board} {table} count {actual}, expected {expected}')
        facts = inventory['boards'][board]
        for table, key in [('seam_dispositions', 'complete_seam_dispositions'),
                           ('unlinked_formed_halves', 'supplemental_station_dispositions')]:
            categories = dict(db.execute(f'SELECT disposition,count(*) FROM {table} WHERE board=? GROUP BY disposition',
                                         (board,)))
            check(categories == facts[key], f'{board} terminal disposition totals differ')
        named = db.execute('''SELECT count(*) FROM (
              SELECT first_offset FROM seams WHERE board=? UNION SELECT second_offset FROM seams WHERE board=?)''',
                           (board,board)).fetchone()[0]
        remainder = db.execute('SELECT count(*) FROM unlinked_formed_halves WHERE board=?', (board,)).fetchone()[0]
        check(named == 2*m and named+remainder == facts['reporting_formed_stations'],
              f'{board} formed station inventory differs from the native payload scan')
    # Compare every detail group with the independently imported component summary.
    audits = (
        ('marked footprints', """SELECT 1 FROM footprints f LEFT JOIN
         (SELECT board, component_id, count(*) AS n,min(first_offset) AS anchor,sum(seam_sign=1) AS pos,
           sum(bond_work_half_gaps) AS bond
          FROM seams GROUP BY board,component_id) s USING(board,component_id)
          WHERE s.n IS NOT f.edges OR s.anchor IS NOT f.anchor_offset OR s.pos IS NOT f.positive_marked_seams
          OR s.bond IS NOT f.bond_work_half_gaps OR s.n IS NOT f.site_work_gaps LIMIT 1"""),
        ('face registers', """SELECT 1 FROM footprints f LEFT JOIN
          (SELECT board,component_id,count(*) AS n,sum(curl) AS boundary,sum(curl!=0) AS charged,
           sum(abs(curl)) AS magnitude,sum(curl*curl) AS squares FROM faces GROUP BY board,component_id) s
          USING(board,component_id) WHERE n IS NOT f.faces OR boundary IS NOT f.curl_sum
          OR charged IS NOT f.nonzero_faces OR magnitude IS NOT 2*f.absolute_curl_half
          OR squares IS NOT 2*f.squared_curl_half LIMIT 1"""),
        ('signed class counts', """SELECT 1 FROM class_counts cc LEFT JOIN (SELECT board,class_id,count(*) n
          FROM footprints GROUP BY board,class_id) f USING (board,class_id) WHERE cc.footprints IS NOT f.n LIMIT 1"""),
        ('chart coordinate sums', '''SELECT 1 FROM footprints WHERE
         (x+y+z) IS NOT (CASE board WHEN 'l13' THEN 3072 WHEN 'l202' THEN 196608 END)
         OR min(x,y,z)<=0 LIMIT 1'''),
        ('delivery counts', """SELECT 1 FROM footprints f LEFT JOIN
          (SELECT board,component_id,count(*) n,sum(active_axis='Z' AND corrected_active=0) nz_lower,
            sum(active_axis='Z' AND corrected_active=1) nz_upper FROM deliveries GROUP BY board,component_id) d
          USING(board,component_id) WHERE coalesce(n,0)!=third_receipts OR coalesce(nz_lower,0)!=lower_z
          OR coalesce(nz_upper,0)!=upper_z LIMIT 1"""),
        ('delivery formation', """SELECT 1 FROM deliveries d WHERE NOT EXISTS (
          SELECT 1 FROM seams s WHERE s.board=d.board AND s.component_id=d.component_id
            AND s.first_offset=min(d.source_offset,d.partner_offset) AND s.second_offset=max(d.source_offset,d.partner_offset)
            AND CASE WHEN s.first_offset=d.source_offset THEN s.first_slot ELSE s.second_slot END=d.source_seam_slot)
          LIMIT 1"""),
        ('named appointment ranks and contact counts', '''SELECT 1 FROM metered_sources m
          JOIN deliveries d USING(board,component_id,receiver_offset)
          JOIN seams s ON s.board=m.board AND s.component_id=m.component_id
            AND s.first_offset=min(d.source_offset,d.partner_offset) AND s.second_offset=max(d.source_offset,d.partner_offset)
          WHERE m.formation_rank!=s.formation_rank OR
            s.first_later_quiet_contacts!=(SELECT count(*) FROM subsequent_contacts c
             WHERE c.board=m.board AND c.component_id=m.component_id AND c.receiver_offset=m.receiver_offset
             AND c.measured_end=(CASE WHEN s.first_offset=d.source_offset THEN 'source' ELSE 'partner' END))
          OR s.second_later_quiet_contacts!=(SELECT count(*) FROM subsequent_contacts c
             WHERE c.board=m.board AND c.component_id=m.component_id AND c.receiver_offset=m.receiver_offset
             AND c.measured_end=(CASE WHEN s.second_offset=d.source_offset THEN 'source' ELSE 'partner' END))
          LIMIT 1'''),
        ('terminal formation inverse', '''SELECT 1 FROM seam_dispositions d
          WHERE NOT EXISTS (SELECT 1 FROM seams s WHERE s.board=d.board AND s.component_id=d.component_id
            AND s.first_offset=min(d.source_offset,d.partner_offset) AND s.second_offset=max(d.source_offset,d.partner_offset))
          LIMIT 1'''),
        ('terminal delivery receipt', '''SELECT 1 FROM seam_dispositions s LEFT JOIN deliveries d
          ON d.board=s.board AND d.component_id=s.component_id AND d.receiver_offset=s.receiver_offset
          WHERE s.disposition='third_in_core' AND (s.source_offset IS NOT d.source_offset
            OR s.partner_offset IS NOT d.partner_offset OR s.receiver_slot IS NOT d.receiver_slot
            OR s.incoming_byte IS NOT d.incoming_byte) LIMIT 1'''),
        ('outgoing delivery coverage', '''SELECT 1 FROM deliveries d LEFT JOIN seam_dispositions s
          ON d.board=s.board AND d.source_offset=s.source_offset
          WHERE s.disposition IS NOT 'third_in_core' OR s.receiver_offset IS NOT d.receiver_offset LIMIT 1'''),
        ('boundary contour source', '''SELECT 1 FROM supplemental_contours c JOIN unlinked_formed_halves h
          ON h.board=c.board AND h.station_offset=c.source_offset WHERE h.station_role!='lower_source'
          OR h.disposition!='third_in_core' OR h.partner_offset IS NOT c.partner_offset
          OR h.receiver_offset IS NOT c.receiver_offset LIMIT 1'''),
        ('boundary contour coverage', '''SELECT 1 FROM unlinked_formed_halves h LEFT JOIN supplemental_contours c
          ON h.board=c.board AND h.station_offset=c.source_offset WHERE h.disposition='third_in_core'
          AND c.source_offset IS NULL LIMIT 1'''),
        ('disjoint boundary population', '''SELECT 1 FROM unlinked_formed_halves h WHERE EXISTS(
          SELECT 1 FROM seams s WHERE s.board=h.board AND s.first_offset=h.station_offset) OR EXISTS(
          SELECT 1 FROM seams s WHERE s.board=h.board AND s.second_offset=h.station_offset) LIMIT 1'''),
        ('transport sources', """SELECT 1 FROM deliveries d LEFT JOIN transport t USING(board,component_id,receiver_offset)
          WHERE t.source_offset IS NOT d.source_offset OR t.partner_offset IS NOT d.partner_offset LIMIT 1"""),
    )
    for label, sql in audits:
        check(db.execute(sql).fetchone() is None, f'Per-record reconciliation failed: {label}')
    check(db.execute('PRAGMA foreign_key_check').fetchone() is None, 'Broken relationship')
    check(db.execute('PRAGMA quick_check').fetchall() == [('ok',)], 'Database integrity check failed')


def build(destination, caches):
    destination.parent.mkdir(parents=True, exist_ok=True)
    fd, filename = tempfile.mkstemp(prefix='.catalogue-', suffix='.sqlite3', dir=destination.parent)
    os.close(fd)
    scratch = Path(filename)
    db = sqlite3.connect(scratch)
    try:
        db.execute('PRAGMA foreign_keys=ON')
        db.execute('PRAGMA journal_mode=OFF')
        db.execute('PRAGMA synchronous=OFF')
        db.execute('PRAGMA cache_size=-100000')
        db.executescript((HERE / 'schema.sql').read_text())
        for name in ('schema.sql', 'screen_geometry.py', 'transport_topology.py', 'settled_contours.lean', 'formed_inventory.py', 'seam_readings.py', 'build.py'):
            provenance(db, HERE/name, name)
        shape_data = local_json(db, 'signed-shapes.json')
        index = RECORDS / 'signed-shape-index.csv.gz'
        provenance(db, index, '../'+index.name, shape_data['index_sha256'])
        for cls in shape_data['classes']:
            db.execute('INSERT INTO classes VALUES (?,?,?,?,?)', (cls['class_id'], cls['native_shape'], cls['seams'],
                       cls['faces'], json.dumps(cls['signature'], separators=(',',':'))))
        for board in BOARDS:
            print('Importing', board, flush=True)
            board_records(db, board, caches[board], shape_data, index)
        named_source_records(db)
        topology_records(db)
        formed_inventory(db)
        for table, columns in (
            ('seams', ('first_offset', 'second_offset')), ('deliveries', ('source_offset', 'partner_offset')),
            ('seam_dispositions', ('component_id','partner_offset','receiver_offset','disposition')),
            ('unlinked_formed_halves', ('partner_offset','receiver_offset','disposition','x','y','z')),
        ):
            for col in columns:
                db.execute(f'CREATE INDEX {table}_{col} ON {table}(board,{col})')
        for col in ('component_id','class_id','shape','readout_group','third_receipts','bond_work_half_gaps',
                    'site_work_gaps','ordered_seam_load_entropy_change_nats','empirical_signed_entropy_nats',
                    'information_bits','topology_status','x','y','z','candidate_interpretation'):
            db.execute(f'CREATE INDEX footprints_{col} ON footprints({col})')
        db.execute('CREATE INDEX transport_outcome ON transport(outcome)')
        db.execute('CREATE INDEX transport_star ON transport(star_comparison)')
        print('Checking per-component totals and relationships', flush=True)
        db.execute('ANALYZE')
        verify(db)
        db.commit()
        db.close()
        scratch.chmod(0o644)
        scratch.replace(destination)
    finally:
        db.close()
        scratch.unlink(missing_ok=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cache', type=Path, default=Path.home()/'.cache'/'oph-particle-catalogue',
                        help='Checksum-verified public inputs, divided into l13/ and l202/')
    parser.add_argument('--l13-cache', type=Path)
    parser.add_argument('--l202-cache', type=Path)
    parser.add_argument('--output', type=Path, default=HERE/'catalogue.sqlite3')
    args = parser.parse_args()
    build(args.output, {'l13': args.l13_cache or args.cache/'l13', 'l202':args.l202_cache or args.cache/'l202'})
    print(args.output)
