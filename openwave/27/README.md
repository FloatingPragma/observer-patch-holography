# OW-27 · A bent light mark, delayed return and shifted clock

**HOLD · Expected mark on the current M10 pin: 🚧. Internal grade on Interval Echo with published records, spherical dust: Demonstrated.** No full-credit request, repin or upstream filing. Reciprocal Seam remains Open on this row. [Official criterion](https://github.com/openwave-labs/openwave/blob/61ec8473738ef1e3abdc0e37c2c4ce9e8abc125c/MODELS.md#L131) · [Official OPH cell](https://github.com/openwave-labs/openwave/blob/61ec8473738ef1e3abdc0e37c2c4ce9e8abc125c/MODELS.md#L463) · [Scored candidate](https://github.com/FloatingPragma/observer-patch-holography/blob/231328679688bf44245ea33c9bbb2c4f2a4cca82/model/candidate_laws/interval_echo_published_records/SCORECARD.md#L161)

[Review text and derivation](PR.md) · [Scientific audit](AUDIT.md) · [Submission checklist](CHECKLIST.md) · [Source and hashes](SOURCE.md) · [Illustrated guide](https://floatingpragma.ai/experiments/reciprocal-seam-row-27.html)

Copy this directory to any location. The first two commands replay the original published tickets with the standard Python library. From the package directory, run

~~~
python3 -B headline.py
python3 -B audit.py
LC_ALL=C shasum -a 256 -c SHA256SUMS
~~~

`RECEIPT.json` is the retained output of the first command. `AUDIT_RECEIPT.json` records the independent check. The two Python programs import no model runtime. The independent solver uses the declared mathematical law and a numerical method distinct from the original acquisition. The numbered packet supplies per-run readings; its versioned scientific inputs and labels are listed in [SOURCE.md](SOURCE.md).

For the larger original acquisition, use the pinned source checkout and its scientific Python environment. From the RER root, run

~~~
python3 -B -m model.candidate_laws.interval_echo.openwave.row_27_metric.dust_exterior.measure
python3 -B -m model.candidate_laws.interval_echo.openwave.row_27_metric.dust_exterior.dust_clocks
~~~

For the checked algebra, run `cd Lean && lake env lean ../openwave/27/ObserverComparisons.lean` in the same Lean project. The remainder of the derivation and the physical assumptions used by the integrators are in [PR.md](PR.md). Archive any future OpenWave release, owner approval, filing URL and maintainer decision separately. This is a review package on HOLD.

For the independent cross-check of both fixed beacons, run `python3 -B fixed_beacons.py` with SciPy available. It shoots the orbit in azimuth between specified terminals, compares the held result to the blank, and checks both directions of clock transfer. [Independent beacon calculation](fixed_beacons.py) · [Expected output](BEACON_AUDIT.json)
