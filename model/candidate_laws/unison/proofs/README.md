# Finite proofs

Each Lean file in this folder states finite implications with explicit hypotheses. A calibration, a clock, a
geometry or a measured rate enters a theorem as an assumption. The statements use real numbers, finite sets and
graphs and name no repair law, so a construction discharges a theorem by establishing its hypotheses on its own
records. The consensus theorems of the home journals and the paired reports are in
[`../Consensus.lean`](../Consensus.lean).

| Folder | What the proofs state |
| --- | --- |
| `receivers/` | A receiver's first-receipt count and three differences recover a position (`InsideOut.lean`). Four independent readings fix the dimension (`FourReadings.lean`). First reports through a comparison interface identify the network around a receiver (`interface/Interface.lean`), and later public comparisons reveal fresh odd placements (`interface/FairBits.lean`). Cuts, return slots and signed steps compare two reports. |
| `diamonds/` | A causal order read from comparisons on one parent diamond (`Diamonds.lean`), bearings and clock gaps between two stations. |
| `cycle/` | The support argument and the length bound of an echo ruler (`Panel.lean`), separation and robustness on the echo basis. |
| `clocks/` | Bounds on clock gains and first-influence brackets in calibrated optical coordinates. |
| `surface/` | Three consecutive local readings, rail and radial readings, and finite identities for the normal translation. |
| `common/` | Balances of area, volume and entropy: a local eligibility test (`loggate/Gate.lean`), contraction of surviving weight, nested balls at matched volume, an information ceiling, the first law on three transfers, the entropy slope of a relay (`settled/relay/Fork.lean`), the current through an interior edge (`settled/survival/`), a symmetric tensor from ten angular reports (`settled/raytensor/`), observation windows and overlapping surveys (`settled/scopes/`), the output register of the sky (`settled/sky/`), rates on a paired local record clock (`settled/skytime/Interval.lean`), and parallax, redshift and chronometry tests. |
| `entropy/` | Capacity and source comparison for a protected seat, fixed-volume obstructions, inversion of incoming-load frequencies and matched-volume tests of two source registers. |
| `mirror/` | Terminal cohorts on a guide, scalar ceilings on retained words, pulse gains and optical tests of a two-arm clock. |
| `openwave/` | Statements for research toward OpenWave rows: reply times and at least three coordinates for a closed six-step cycle (`echo/`), a fork, a local exchange and first-arrival radii (`world/`), a local detector under a repeated finite release and the recurrence of a pair (`row_04/`), radar and optical tests of a static spherical exterior (`row_26/`), a paired clock, a clock on a monitored return and three static clocks (`row_27/`). |

## Checking them

The proofs import Mathlib and the library in [`Lean/`](../../../../Lean/README.md). Build the library once, then
type-check every proof kept beside the laws:

```bash
(cd Lean && lake build)
python3 tools/check_experiment_lean.py
python3 tools/check_lean_library.py
```

The first check compiles a file that another proof imports by its file name (for example `import Window`) before
the file that imports it. The second rejects an admission, an axiom or compiled evaluation in any Lean file. A file
without such an import also checks on its own:

```bash
cd Lean && lake env lean ../model/candidate_laws/unison/proofs/cycle/Panel.lean
```
