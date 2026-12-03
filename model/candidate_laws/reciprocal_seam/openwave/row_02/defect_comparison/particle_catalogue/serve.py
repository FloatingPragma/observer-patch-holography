"""Serve the local Reciprocal Seam research catalogue and persistent annotations."""
import argparse
from contextlib import closing
from functools import partial
from hashlib import sha256
from http import HTTPStatus
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
import json
from pathlib import Path
import re
import sqlite3
from urllib.parse import parse_qs, unquote, urlsplit


HERE = Path(__file__).resolve().parent
DEFAULT_ATLAS = HERE.parents[7] / "experiment-atlas"
PAGE = "/reciprocal-seam-particle-catalogue.html"
DETAIL_ROUTE = re.compile(r"/api/footprints/(l13|l202)/(\d{1,12})(/annotation)?")
STATION_ROUTE = re.compile(r"/api/unmapped/(l13|l202)/(\d{1,12})/annotation")
LIST_FIELDS = (
    "board", "component_id", "shape", "class_id", "edges", "faces", "positive_marked_seams",
    "third_receipts", "lower_z", "upper_z", "site_work_gaps", "bond_work_half_gaps",
    "endpoint_load_entropy_change_nats", "ordered_seam_load_entropy_change_nats",
    "empirical_signed_entropy_nats", "information_bits", "topology_status", "tested_deliveries",
    "readout_group", "anchor_offset", "x", "y", "z",
)
SORT = {field: "f." + field for field in LIST_FIELDS}
SORT["name"] = "a.name COLLATE NOCASE"
FILTERS = {"board": "board", "shape": "shape", "class_id": "class_id",
           "status": "topology_status", "receiver": "readout_group"}
ANNOTATION_SCHEMA = """
CREATE TABLE IF NOT EXISTS {} (
  board TEXT NOT NULL, component_id INTEGER NOT NULL,
  name TEXT, note TEXT NOT NULL, tags TEXT NOT NULL, version INTEGER NOT NULL,
  PRIMARY KEY(board,component_id)
) WITHOUT ROWID
"""


class APIError(Exception):
    def __init__(self, status, message):
        self.status = status
        super().__init__(message)


def pack(value):
    # The Level 202 full addresses exceed both SQLite integer and JS number precision.
    if isinstance(value, int) and abs(value) > 2**53 - 1:
        return str(value)
    if isinstance(value, dict):
        return {key: pack(item) for key, item in value.items()}
    if isinstance(value, list):
        return [pack(item) for item in value]
    return value


def records(db, query, params=()):
    return [dict(row) for row in db.execute(query, params)]


def integer(value, minimum, maximum, label):
    try:
        result = int(value)
        if not minimum <= result <= maximum:
            raise ValueError
    except (ValueError, TypeError):
        raise APIError(400, f"{label} must be an integer between {minimum} and {maximum}.") from None
    return result


class Catalogue:
    def __init__(self, evidence_path, annotation_path):
        if not evidence_path.is_file():
            raise FileNotFoundError(f"Build the catalogue first. Missing {evidence_path}")
        self.evidence_uri = evidence_path.resolve().as_uri() + "?mode=ro"
        self.annotation_path = annotation_path.resolve()
        if self.annotation_path == evidence_path.resolve():
            raise ValueError("Choose separate files for the measurements and annotations.")
        self.annotation_path.parent.mkdir(parents=True, exist_ok=True)
        with closing(self.connect()) as db:
            db.execute("PRAGMA main.journal_mode=WAL")
            for annotations in ("annotations", "station_annotations"):
                db.execute(ANNOTATION_SCHEMA.format(annotations))
            boards = records(db, "SELECT * FROM boards ORDER BY level")
            for board in boards:
                board.update(id=board["board"], label=f"Level {board['level']} " +
                             ("patch" if board["level"] == 13 else "slice"),
                             footprints=board["expected_footprints"])
            self.boards = {board["id"]: board for board in boards}
            self.source_hashes = dict(db.execute("SELECT name,sha256 FROM provenance"))
            audit = self.registered_json(HERE / "transport-topology.json")
            self.meta = {"boards": boards, "coverage": {
                board: data["archive_coverage"] for board, data in audit["boards"].items()
            }, "totals": {
                "footprints": sum(b["footprints"] for b in boards),
                "seams": sum(b["expected_seams"] for b in boards),
                "deliveries": sum(b["expected_receipts"] for b in boards),
                "confirmed": audit["topology_certified_deliveries"],
            }}
            for field, table, column in (
                ("shapes", "classes", "native_shape"), ("classes", "classes", "class_id"),
                ("statuses", "footprints", "topology_status"), ("receivers", "footprints", "readout_group"),
                ("outcomes", "transport", "outcome"), ("stars", "transport", "star_comparison"),
            ):
                self.meta[field] = [row[0] for row in db.execute(
                    f"SELECT DISTINCT {column} FROM {table} ORDER BY {column}")]
        self.panels = {}
        for field, filename, key in (("contacts", "screen-traces.json", "cases"),
                                     ("metered_sources", "inverse-transport.json", "sources")):
            panel = self.registered_json(HERE.parent / filename)
            for item in panel[key]:
                self.panels.setdefault((item["board"], item["component_id"]), {}).setdefault(field, []).append(item)

    def registered_json(self, path):
        source = path.read_bytes()
        if sha256(source).hexdigest() != self.source_hashes[path.name]:
            raise ValueError(f"{path.name} differs from the database input. Rebuild before serving it.")
        return json.loads(source)

    def connect(self):
        db = sqlite3.connect(self.annotation_path, uri=True, timeout=10)
        db.row_factory = sqlite3.Row
        db.execute("ATTACH DATABASE ? AS measured", (self.evidence_uri,))
        return db

    def station_offsets(self, address, board):
        if not re.fullmatch(r"[0-9]{1,160}", address):
            raise APIError(400, "Enter a decimal native station offset or full address.")
        value = int(address)
        offsets = []
        for board_id, info in self.boards.items():
            if board and board != board_id:
                continue
            width = 2**20 if board_id == "l13" else 2**32
            offset = value if value < width else value - int(info["address_base"])
            if 0 <= offset < width:
                offsets.append((board_id, offset))
        return offsets

    def search(self, db, request):
        params = {key: values[-1].strip() for key, values in request.items() if values[-1].strip()}
        unknown = params.keys() - (FILTERS.keys() | {"q", "station", "sort", "order", "limit", "offset", "outcome", "star"})
        if unknown:
            raise APIError(400, "Unknown query field.")
        sort, order = params.get("sort", "component_id"), params.get("order", "asc")
        if sort not in SORT or order not in ("asc", "desc"):
            raise APIError(400, "Unknown sort field or direction.")
        limit = integer(params.get("limit", 25), 1, 100, "Limit")
        offset = integer(params.get("offset", 0), 0, 2**31-1, "Offset")
        terms, args = [], []
        for param, column in FILTERS.items():
            if param in params:
                terms.append("f." + column + " = ?")
                args.append(params[param])
        q = params.get("q", "")
        if len(q) > 256:
            raise APIError(400, "Search text exceeds 256 characters.")
        if q:
            # Search the writable subset independently, so free text does not scan
            # 568,153 unannotated immutable records. Numeric aliases remain searchable.
            terms.append("""(f.component_id = ? OR (f.board,f.component_id) IN (
                SELECT board,component_id FROM annotations WHERE instr(lower(coalesce(name,'')),lower(?))
                OR instr(lower(note),lower(?)) OR EXISTS
                (SELECT 1 FROM json_each(annotations.tags) WHERE instr(lower(value),lower(?)))))""")
            key = int(q) if re.fullmatch(r"[0-9]{1,12}", q) else -1
            args.extend((key, q, q, q))
        transport_terms = []
        for param, column in (("outcome", "outcome"), ("star", "star_comparison")):
            if param in params:
                transport_terms.append(column + " = ?")
                args.append(params[param])
        if transport_terms:
            terms.append("(f.board,f.component_id) IN (SELECT board,component_id FROM transport WHERE " +
                         " AND ".join(transport_terms) + ")")
        if "station" in params:
            selects = []
            for board, offset_key in self.station_offsets(params["station"], params.get("board")):
                for table, column in (("seams", "first_offset"), ("seams", "second_offset"),
                                      ("seam_dispositions", "receiver_offset")):
                    selects.append(f"SELECT board,component_id FROM {table} WHERE board=? AND {column}=?")
                    args.extend((board, offset_key))
            terms.append("(f.board,f.component_id) IN (" + " UNION ALL ".join(selects) + ")" if selects else "0")
        where = " WHERE " + " AND ".join(terms) if terms else ""
        fields = ", ".join("f." + field for field in LIST_FIELDS)
        total = (db.execute("SELECT count(*) FROM footprints f" + where, args).fetchone()[0]
                 if terms else self.meta["totals"]["footprints"])
        # Put unavailable readings and unnamed records after known values in either direction.
        order_by = SORT[sort] + " " + order.upper() + " NULLS LAST, f.board, f.component_id"
        rows = records(db, "SELECT " + fields + ", a.name FROM footprints f LEFT JOIN annotations a "
                       "USING(board,component_id)" + where + " ORDER BY " + order_by + " LIMIT ? OFFSET ?",
                       [*args, limit, offset])
        return {"total": total, "rows": rows, "limit": limit, "offset": offset}

    def unmapped(self, db, request):
        if request.keys() - {"q", "board", "limit", "offset"}:
            raise APIError(400, "Unknown station query field.")
        params = {key: values[-1].strip() for key, values in request.items()}
        limit = integer(params.get("limit", 25), 1, 100, "Limit")
        offset = integer(params.get("offset", 0), 0, 2**31-1, "Offset")
        terms, args = [], []
        if params.get("board"):
            terms.append("h.board=?")
            args.append(params["board"])
        if params.get("q"):
            alternatives = []
            q = params["q"]
            if len(q) > 256:
                raise APIError(400, "Search text exceeds 256 characters.")
            if re.fullmatch(r"[0-9]{1,160}", q):
                for board, station in self.station_offsets(q, params.get("board")):
                    alternatives.append("(h.board=? AND h.station_offset=?)")
                    args.extend((board, station))
            alternatives.extend(("instr(lower(a.name),lower(?))", "instr(lower(a.note),lower(?))",
                                 "EXISTS (SELECT 1 FROM json_each(a.tags) WHERE instr(lower(value),lower(?)))"))
            args.extend((q, q, q))
            terms.append("(" + " OR ".join(alternatives) + ")")
        sources = (" FROM unlinked_formed_halves h LEFT JOIN station_annotations a "
                   "ON a.board=h.board AND a.component_id=h.station_offset")
        where = " WHERE " + " AND ".join(terms) if terms else ""
        total = db.execute("SELECT count(*)" + sources + where, args).fetchone()[0]
        rows = records(db, "SELECT h.*" + sources + where + " ORDER BY h.board,h.station_offset LIMIT ? OFFSET ?",
                       [*args, limit, offset])
        for row in rows:
            key = (row["board"], row["station_offset"])
            row["annotation"] = self.annotation(db, key, station=True)
            row["station_address"] = str(int(self.boards[key[0]]["address_base"]) + key[1])
            if row["disposition"] == "third_in_core":
                contour = db.execute("SELECT * FROM supplemental_contours WHERE board=? AND source_offset=?", key).fetchone()
                if contour is not None:
                    row["contour"] = dict(contour)
        return {"total": total, "rows": rows, "limit": limit, "offset": offset}

    @staticmethod
    def annotation(db, key, station=False):
        table = "station_annotations" if station else "annotations"
        row = db.execute(f"SELECT name,note,tags,version FROM {table} WHERE board=? AND component_id=?", key).fetchone()
        return ({"name": row["name"], "note": row["note"], "tags": json.loads(row["tags"]), "version": row["version"]}
                if row else {"name": None, "note": "", "tags": [], "version": 0})

    def detail(self, db, key):
        row = db.execute("SELECT * FROM footprints WHERE board=? AND component_id=?", key).fetchone()
        if row is None:
            raise APIError(404, "Unknown footprint in this board.")
        annotation = self.annotation(db, key)
        footprint = dict(row)
        footprint["name"] = annotation["name"]
        board = self.boards[key[0]]
        footprint["anchor_address"] = str(int(board["address_base"]) + row["anchor_offset"])
        deliveries = records(db, "SELECT d.*, t.* FROM deliveries d JOIN transport t "
                             "USING(board,component_id,receiver_offset) WHERE d.board=? AND d.component_id=? "
                             "ORDER BY d.receiver_offset", key)
        evidence = {
            "footprint_boundary": "Every marked seam joins two included faces with opposite contributions. "
                                  "Their signed sum over this complete footprint is zero.",
            "enclosing_measurement": "Face and perimeter sums use settled strict-repair readings. "
                                     "A shared face contributes the very same observation at both stations.",
            "topological_particle": "Open. Identification needs an independent enclosing observable that follows "
                                    "the same partner-tagged excitation under transfer and survives contour deformation.",
        }
        detail = {"footprint": footprint, "annotation": annotation, "evidence": evidence, "deliveries": deliveries,
                  "faces": records(db, "SELECT * FROM faces WHERE board=? AND component_id=? ORDER BY face_id", key),
                  "seams": records(db, "SELECT * FROM seams WHERE board=? AND component_id=? ORDER BY first_offset,first_slot", key),
                  "dispositions": records(db, "SELECT * FROM seam_dispositions WHERE board=? AND component_id=? ORDER BY source_offset", key)}
        for field in ("contacts", "metered_sources"):
            detail[field] = self.panels.get(key, {}).get(field, [])
        return detail

    def save(self, db, key, data, station=False):
        if not isinstance(data, dict) or set(data) != {"name", "note", "tags", "version"}:
            raise APIError(400, "Supply name, note, tags and the loaded version.")
        name, note, tags, version = (data[k] for k in ("name", "note", "tags", "version"))
        if name is not None and (type(name) is not str or len(name) > 160):
            raise APIError(400, "Names may contain up to 160 characters.")
        if type(note) is not str or len(note) > 12000:
            raise APIError(400, "Notes may contain up to 12,000 characters.")
        if (not isinstance(tags, list) or len(tags) > 32 or
                any(type(t) is not str or not 1 <= len(t.strip()) <= 80 for t in tags)):
            raise APIError(400, "Supply at most 32 tags of 1–80 characters each.")
        if type(version) is not int or not 0 <= version < 2**53-1:
            raise APIError(400, "Invalid annotation version.")
        entity, column, table = (("unlinked_formed_halves", "station_offset", "station_annotations") if station
                                 else ("footprints", "component_id", "annotations"))
        if not db.execute(f"SELECT 1 FROM {entity} WHERE board=? AND {column}=?", key).fetchone():
            raise APIError(404, "Unknown record in this board.")
        with db:
            # Acquire the writable database lock in the write itself. One compare-
            # and-swap wins even when two tabs simultaneously save the first edit.
            values = (*key, (name or "").strip() or None, note, json.dumps(list(dict.fromkeys(t.strip() for t in tags))))
            if version == 0:
                update = db.execute(f"INSERT INTO {table} VALUES (?,?,?,?,?,1) ON CONFLICT DO NOTHING", values)
            else:
                update = db.execute(f"UPDATE {table} SET name=?,note=?,tags=?,version=version+1 "
                                    "WHERE board=? AND component_id=? AND version=?", (*values[2:], *key, version))
            if update.rowcount != 1:
                raise APIError(409, "Another reader saved a newer annotation. Reload the current version.")
            saved = self.annotation(db, key, station=station)
        return saved


class Handler(SimpleHTTPRequestHandler):
    def __init__(self, *args, catalogue, atlas, **kwargs):
        self.catalogue = catalogue
        self.atlas = atlas
        super().__init__(*args, directory=str(atlas), **kwargs)

    def as_json(self, data, status=200):
        encoded = json.dumps(pack(data), ensure_ascii=True, allow_nan=False).encode()
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(encoded)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(encoded)

    def serve_api(self, path, query, writing=False):
        try:
            if self.headers.get("Host", "").split(":")[0] not in ("127.0.0.1", "localhost"):
                raise APIError(403, "The catalogue accepts local requests.")
            match = DETAIL_ROUTE.fullmatch(path)
            station_match = STATION_ROUTE.fullmatch(path)
            with closing(self.catalogue.connect()) as db:
                if writing:
                    if not (match and match[3]) and not station_match:
                        raise APIError(404, "Unknown annotation route.")
                    origin = self.headers.get("Origin")
                    if origin and origin != "http://" + self.headers["Host"]:
                        raise APIError(403, "Open the catalogue on the local server to edit annotations.")
                    if self.headers.get_content_type() != "application/json":
                        raise APIError(415, "Send JSON for an annotation.")
                    size = integer(self.headers.get("Content-Length", 0), 1, 150000, "Body length")
                    try:
                        data = json.loads(self.rfile.read(size))
                    except (ValueError, UnicodeError):
                        raise APIError(400, "The annotation body could not be read as JSON.") from None
                    route = station_match or match
                    response = self.catalogue.save(db, (route[1], int(route[2])), data, station=bool(station_match))
                elif path == "/api/meta":
                    response = self.catalogue.meta
                elif path == "/api/footprints":
                    response = self.catalogue.search(db, parse_qs(query))
                elif path == "/api/unmapped":
                    response = self.catalogue.unmapped(db, parse_qs(query))
                elif match and not match[3]:
                    response = self.catalogue.detail(db, (match[1], int(match[2])))
                else:
                    raise APIError(404, "Unknown catalogue route.")
            self.as_json(response)
        except APIError as err:
            self.as_json({"error": str(err)}, err.status)
        except sqlite3.OperationalError as err:
            self.log_error("%s", err)
            self.as_json({"error": "The catalogue could not complete this query. Try again."}, 503)

    def do_GET(self):
        target = urlsplit(self.path)
        if target.path.startswith("/api/"):
            return self.serve_api(target.path, target.query)
        if target.path == "/":
            self.send_response(HTTPStatus.FOUND)
            self.send_header("Location", PAGE + ("?" + target.query if target.query else ""))
            self.end_headers()
            return
        super().do_GET()

    def send_head(self):
        path = unquote(urlsplit(self.path).path).lstrip("/")
        destination = (self.atlas / path).resolve()
        if (not destination.is_relative_to(self.atlas) or any(p.startswith(".") for p in Path(path).parts)
                or not destination.is_file()):
            self.send_error(404)
            return None
        return super().send_head()

    def do_PUT(self):
        target = urlsplit(self.path)
        self.serve_api(target.path, target.query, writing=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--db", type=Path, default=HERE / "catalogue.sqlite3")
    parser.add_argument("--annotations", type=Path, default=HERE / "annotations.sqlite3")
    parser.add_argument("--atlas", type=Path, default=DEFAULT_ATLAS)
    parser.add_argument("--port", type=int, default=8765)
    args = parser.parse_args()
    if not (args.atlas / PAGE[1:]).is_file():
        parser.error(f"Atlas page missing in {args.atlas}. Supply --atlas with the experiment-atlas checkout.")
    catalogue = Catalogue(args.db, args.annotations)
    handler = partial(Handler, catalogue=catalogue, atlas=args.atlas.resolve())
    with ThreadingHTTPServer(("127.0.0.1", args.port), handler) as server:
        print(f"Catalogue at http://127.0.0.1:{server.server_port}{PAGE}", flush=True)
        server.serve_forever()


if __name__ == "__main__":
    main()
