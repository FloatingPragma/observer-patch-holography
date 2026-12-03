"""Exercise the research DB API with a disposable annotation database."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from model.candidate_laws.reciprocal_seam.openwave.row_02.defect_comparison.particle_catalogue.serve import (
    APIError, Catalogue, HERE,
)


@unittest.skipUnless((HERE / "catalogue.sqlite3").is_file(), "Build the indexed catalogue first.")
class CatalogueChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        scratch = TemporaryDirectory()
        cls.addClassCleanup(scratch.cleanup)
        cls.app = Catalogue(HERE / "catalogue.sqlite3", Path(scratch.name) / "annotations.sqlite3")

    def test_receiver_to_source_and_enclosing_measurements(self):
        board, receiver_offset = "l202", 1430280587
        address = str(int(self.app.boards[board]["address_base"]) + receiver_offset)
        with closing(self.app.connect()) as db:
            matches = self.app.search(db, {"board": [board], "station": [address]})
            self.assertIn(4290841757, {row["component_id"] for row in matches["rows"]})
            data = self.app.detail(db, (board, 4290841757))
            delivery = next(d for d in data["deliveries"] if d["receiver_offset"] == receiver_offset)
            self.assertEqual((delivery["source_star_sum"], delivery["receiver_star_sum"]), (-1, 0))
            self.assertEqual([delivery[f"receiver_curl_{i}"] for i in range(3)], [0, 0, 0])
            self.assertEqual(len(data["seams"]), len(data["dispositions"]))

    def test_unlinked_stations_and_contour_coverage(self):
        with closing(self.app.connect()) as db:
            self.assertEqual(self.app.unmapped(db, {"board": ["l13"]})["total"], 457)
            self.assertEqual(self.app.unmapped(db, {"board": ["l202"]})["total"], 1864)
            board, station = db.execute("SELECT board,source_offset FROM supplemental_contours "
                                        "WHERE forming_faces_covered=2 AND covered_faces=3 LIMIT 1").fetchone()
            item, = self.app.unmapped(db, {"board": [board], "q": [str(station)]})["rows"]
            self.assertEqual(item["contour"]["outcome"], "shared_only")
            self.assertEqual(item["x"] + item["y"] + item["z"], 196608)

    def test_first_edit_race_and_note_persistence(self):
        key = ("l13", 499)
        def write(name):
            with closing(self.app.connect()) as db:
                try:
                    return self.app.save(db, key, {"name": name, "note": "One formed seam",
                                                   "tags": ["dipole"], "version": 0})
                except APIError as exc:
                    return exc.status
        with ThreadPoolExecutor(max_workers=2) as executor:
            results = list(executor.map(write, ("first choice", "second choice")))
        self.assertIn(409, results)
        saved, = [r for r in results if isinstance(r, dict)]
        with closing(self.app.connect()) as reopened:
            self.assertEqual(self.app.detail(reopened, key)["annotation"], saved)
            self.assertEqual(self.app.search(reopened, {"q": ["dipole"]})["rows"][0]["component_id"], key[1])
            updated = self.app.save(reopened, key, {**saved, "note": "Revised"})
            self.assertEqual(updated["version"], 2)
            station = self.app.unmapped(reopened, {"limit": ["1"]})["rows"][0]
            self.app.save(reopened, (station["board"], station["station_offset"]),
                          {"name": "station", "note": "", "tags": [], "version": 0}, station=True)
            self.assertEqual(self.app.unmapped(reopened, {"q": ["station"]})["total"], 1)
            self.assertEqual(self.app.search(reopened, {"q": ["station"]})["total"], 0)


if __name__ == "__main__":
    unittest.main()
