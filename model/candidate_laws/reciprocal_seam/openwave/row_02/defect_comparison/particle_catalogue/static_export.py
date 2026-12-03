"""Export the measured catalogue for static web hosting. Private annotations stay on their device."""
import argparse
from contextlib import closing
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory

from .serve import Catalogue, DEFAULT_ATLAS, HERE, LIST_FIELDS

CHUNK = 4096
TABLES = ("footprints", "faces", "seams", "deliveries", "transport", "seam_dispositions")
STYLE = ("board", "class_id", "shape", "edges", "faces", "positive_marked_seams", "site_work_gaps",
         "bond_work_half_gaps", "endpoint_load_entropy_change_nats", "ordered_seam_load_entropy_change_nats",
         "information_bits")
READOUT = ("third_receipts", "lower_z", "upper_z", "readout_group", "tested_deliveries",
           "topology_status", "empirical_signed_entropy_nats")
FACTS = ("component_id", "anchor_offset", "x", "y", "z")


def dump_file(output, name, raw):
    digest = sha256(raw).hexdigest()
    filename = f"{name}-{digest[:16]}.gz"
    target = output / filename
    data = gzip.compress(raw, compresslevel=6, mtime=0)
    if not target.exists() or target.read_bytes() != data:
        temp = target.with_suffix(".tmp")
        temp.write_bytes(data)
        temp.replace(target)
    return {"file": filename, "sha256": digest, "bytes": len(data), "expanded": len(raw)}


def fields(columns, alias=None):
    return ",".join((alias + "." if alias else "") + col for col in columns)


def build_search(db):
    for table, cols in (("styles", STYLE), ("readouts", READOUT)):
        db.execute(f"CREATE TABLE {table} AS SELECT DISTINCT {fields(cols)} FROM src.footprints")
        db.execute(f"CREATE INDEX {table}_key ON {table}({fields(cols)})")
    join = lambda cols, alias: " AND ".join(f"{alias}.{col} IS f.{col}" for col in cols)
    db.execute(f"""CREATE TABLE facts AS SELECT {fields(FACTS, 'f')},s.rowid style,r.rowid readout
                    FROM src.footprints f JOIN styles s ON {join(STYLE, 's')}
                    JOIN readouts r ON {join(READOUT, 'r')} ORDER BY f.component_id,f.board""")
    db.execute("CREATE INDEX facts_id ON facts(component_id)")
    db.execute(f"""CREATE VIEW footprints AS SELECT {fields(FACTS,'f')},{fields(STYLE,'s')},{fields(READOUT,'r')}
                   FROM facts f JOIN styles s ON s.rowid=f.style JOIN readouts r ON r.rowid=f.readout""")
    db.execute("CREATE TABLE transport AS SELECT DISTINCT board,component_id,outcome,star_comparison FROM src.transport")
    db.execute("CREATE INDEX transport_selection ON transport(outcome,star_comparison)")
    db.execute("CREATE TABLE notes(board TEXT,component_id INTEGER,name TEXT,note TEXT,tags TEXT,PRIMARY KEY(board,component_id))")
    for op in ("EXCEPT",):
        for left, right in (("footprints", "src.footprints"), ("src.footprints", "footprints")):
            bad = db.execute(f"SELECT {fields(LIST_FIELDS)} FROM {left} {op} "
                             f"SELECT {fields(LIST_FIELDS)} FROM {right} LIMIT 1").fetchone()
            if bad:
                raise ValueError("Static search index differs from the native measurement table")
    if db.execute("SELECT count(*) FROM facts").fetchone() != db.execute("SELECT count(*) FROM src.footprints").fetchone():
        raise ValueError("Static footprint count differs")


def export(source, output):
    output.mkdir(parents=True, exist_ok=True)
    source = source.resolve()
    with TemporaryDirectory() as temporary:
        folder = Path(temporary)
        api = Catalogue(source, folder / "discarded-notes.sqlite3")
        manifest = {"format": 1, "meta": api.meta, "fields": LIST_FIELDS, "parts": [], "routes": {},
                    "release": "reciprocal-seam-v3", "panels": {}, "source_hashes": api.source_hashes}
        for (board, key), values in api.panels.items():
            manifest["panels"][f"{board}/{key}"] = values
        with closing(api.connect()) as science:
            manifest["evidence"] = api.detail(science, ("l13", 499))["evidence"]

        def sqlite_file(name, write):
            path = folder / "working.sqlite3"
            path.unlink(missing_ok=True)
            with closing(sqlite3.connect(path, uri=True)) as db:
                db.execute("PRAGMA journal_mode=OFF")
                db.execute("ATTACH DATABASE ? AS src", (source.as_uri()+"?mode=ro",))
                write(db)
                db.commit()
            return dump_file(output, name, path.read_bytes())

        manifest["search"] = sqlite_file("search", build_search)
        print("Search index verified", flush=True)
        with closing(sqlite3.connect(source.as_uri()+"?mode=ro", uri=True)) as science:
            for board in api.boards:
                ids = [r[0] for r in science.execute("SELECT component_id FROM footprints WHERE board=? ORDER BY component_id", (board,))]
                for start in range(0, len(ids), CHUNK):
                    keys = ids[start:start+CHUNK]
                    def write_part(db):
                        for table in TABLES:
                            db.execute(f"CREATE TABLE {table} AS SELECT * FROM src.{table} "
                                       "WHERE board=? AND component_id BETWEEN ? AND ? ORDER BY component_id",
                                       (board, keys[0], keys[-1]))
                        if db.execute("SELECT count(*) FROM footprints").fetchone()[0] != len(keys):
                            raise ValueError("Detail shard misses a footprint")
                    part = sqlite_file(board+"-"+str(start//CHUNK), write_part)
                    manifest["parts"].append({**part, "board": board, "first":keys[0], "last":keys[-1], "count":len(keys)})
                def write_routes(db):
                    db.execute("CREATE TABLE stations(station INTEGER,component_id INTEGER,PRIMARY KEY(station,component_id)) WITHOUT ROWID")
                    for table, col in (("seams","first_offset"),("seams","second_offset"),("seam_dispositions","receiver_offset")):
                        db.execute(f"INSERT OR IGNORE INTO stations SELECT {col},component_id FROM src.{table} "
                                   f"WHERE board=? AND {col} IS NOT NULL", (board,))
                manifest["routes"][board] = sqlite_file(board+"-stations", write_routes)
                print(board, len(ids), "footprints written", flush=True)
        def write_unmapped(db):
            for table in ("unlinked_formed_halves", "supplemental_contours"):
                db.execute(f"CREATE TABLE {table} AS SELECT * FROM src.{table}")
        manifest["unmapped"] = sqlite_file("additional-stations", write_unmapped)
        target = output/"catalogue.json"
        tmp = target.with_suffix(".tmp")
        tmp.write_text(json.dumps(manifest, ensure_ascii=False, separators=(",",":"))+"\n")
        tmp.replace(target)
        return manifest


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--db", type=Path, default=HERE/"catalogue.sqlite3")
    parser.add_argument("--out", type=Path, default=DEFAULT_ATLAS/"LSS/data/catalogue")
    args = parser.parse_args()
    export(args.db, args.out)
