# Reciprocal Seam excitation catalogue

Observers identify a formation by the two stations that agree on a strict repair. A **footprint** groups adjoining faces connected through these marked seams. Each repair produces two weak halves. The catalogue names the stations that held them, records who subsequently read one, and compares enclosing measurements using native face identities. The editable name belongs to that particular research record. [Topology test and finite implication](TOPOLOGY.md)

| Observer records | Level 13, trimmed first shard | Level 202, radius-3,000 core |
|---|---:|---:|
| Reporting stations | 1,024,144 | 13,504,501 |
| Complete footprints | 39,823 | 528,330 |
| Strict seams in those footprints | 43,540 | 576,998 |
| Distinct station records holding a repair-formed half | 87,537 | 1,155,860 |
| Of those, stations outside complete footprints | 457 | 1,864 |
| Third-observer bookings with a complete source footprint | 5,544 | 74,020 |
| Additional in-core third bookings with incomplete source geometry | 30 | 87 |

The inventory reconciles native station identities, including the less frequent cases where a partner or route crosses the reporting boundary. The archived prepared reference stocks have their own counts. A third-station weak reading must retain its board, tagged source and original partner to identify a particular formation. The complete-footprint and supplemental station views preserve the evidence at their respective resolutions. [Native inventory](formed-inventory.json) · [Coverage audit](transport-topology.json)

## Querying the Atlas

Open the catalogue on the local server. Search by component ID, native station offset, full decimal station address or annotation. Select a board and order by a screen coordinate to browse spatially. Filter by both forming-face outcome and enclosure outcome to require both comparisons on **one delivery**. The footprint detail retains each seam, its source and partner, its terminal disposition, and any independently recorded receiving measurements. Annotations include a name, notes and tags. Concurrent edits report a version conflict. [Level 202 lower-branch witness](http://127.0.0.1:8765/reciprocal-seam-particle-catalogue.html?board=l202&id=4290841757) · [Catalogue](http://127.0.0.1:8765/reciprocal-seam-particle-catalogue.html)

From the `reverse-engineering-reality` checkout, start the existing database with Python 3.11 or later.

```sh
python3 -m model.candidate_laws.reciprocal_seam.openwave.row_02.defect_comparison.particle_catalogue.serve
```

On a fresh checkout, build the indexed SQLite file first. The build uses NumPy, the research tables in this directory and the checksum-verified published catalogue inputs. Use the research virtual environment for the build.

```sh
.venv/bin/python -m model.candidate_laws.reciprocal_seam.openwave.row_02.defect_comparison.particle_catalogue.build
```

`catalogue.sqlite3` contains the measurements. The rebuild checks the source digests and relationships before replacing this file. `annotations.sqlite3` stores edits separately. To keep notes in another directory, pass `--annotations /path/to/notes.sqlite3`. Restart the server after rebuilding to refresh its coverage summary. The database is available for direct SQLite queries. [Schema](schema.sql) · [Build and validation](build.py) · [Local HTTP service](serve.py)

## Reading a measurement

| Field | What observers read |
|---|---|
| Source and receiver perimeters | Sum the signed strict-repair increments along the outside of the station’s three adjoining faces. A complete perimeter has an independent check against the sum of the individual faces. |
| Formation rank and later quiet contacts | Compare the registered order of service at the forming seam and count subsequent ordinary quiet contacts at its ends. Ranks describe appointments. Proper times would require clock records. |
| Formation work | Site work is in site-meter gaps. Bond work is in half-gaps of the bond meter. The local work registers can be summed across the footprint. Rest energy requires a matched vacuum reference. Recoil requires an independent calibrated mechanical response. |
| Sharp-load entropy | Before/after differences of the Shannon entropy for the specified endpoint or ordered seam-load register, in nats. |
| Weak-sign entropy | Shannon entropy of the observed lower and upper Z counts. A blank means there is no Z sample. A zero with samples means only one sign was observed. |
| Class information | For class count `n` among the board’s `N` complete footprints, the self-information of observing that signed class is `log2(N/n)` bits when sampling footprints uniformly. Rarer classes receive higher values. |
| Screen x, y, z | Exact integer barycentric coordinates for the centroid of the smallest-address forming endpoint, or the named station in the supplemental view. They sum to 3,072 on Level 13 and 196,608 on Level 202. Each board uses its own ancestor triangle and orientation. A holographic bulk position needs an independent ranging measurement. |

The 39 signed classes compare adjacency and face sums up to a global change of sign convention. The observer histories contain both equal and differing signed readings at source and receiver. A topological-particle identification requires an enclosure that responds to the same tagged excitation moving, survives quiet contour deformation, and distinguishes holding the excitation at its source. User-assigned names preserve that scientific grade. [Work and entropy definitions](../DATA_DICTIONARY.md) · [Per-seam chronology](seam-readings.json) · [Address chart](screen_geometry.py) · [Transport test](TOPOLOGY.md)

Level 202 component **4293383343** gives a concrete target for that experiment. It contains three marked seams. The calibrated lower branch on its matched preparation reads −0.99647 code-charge units, with a 95% interval of −1.04501 to −0.95114. The source and registered receiver each read an outer sum of −2, and one distinct receiver face has a matching signed magnitude. Component **4290841757** also has a lower-branch charge reading near −1. Its outer sums are −1 at the source and zero at the receiver. Comparing the actual deliveries exposes a degeneracy that a search on charge alone would miss. [Equal source and receiver readings](http://127.0.0.1:8765/reciprocal-seam-particle-catalogue.html?board=l202&id=4293383343) · [Zero receiver reading](http://127.0.0.1:8765/reciprocal-seam-particle-catalogue.html?board=l202&id=4290841757)
