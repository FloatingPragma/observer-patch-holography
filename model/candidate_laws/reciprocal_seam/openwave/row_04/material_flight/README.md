# Does the material disturbance carry a freely travelling particle?

**A one-unit change in a sharp load travelled from station 11 through 10 to 13 in the ordinary Reciprocal Seam process.** Two later neighbours agreed on its arrival. At station 13 the native repair had produced a fresh weak pair with 10. A complete five-level reference test gives probability 1 of recovering the initially prepared stock at 11 and 1/25 at 13. On homogeneous sharp backgrounds we can also bound the support of a compact material disturbance at every primary cut. These results distinguish free travel of a change in material readings from free travel of the prepared stock. The test uses the released Level 1 sphere, with 80 stations and 105 mutually enrolled primary contacts. [Protocol and prior evidence](DESIGN.md) · [Complete receipts and all trials](results.json)

## What observers compared at 11, 10 and 13

On the sham preparation, 11 began vacant. On the trial it began with one native five-level stock and its local reference. All other preparations, consents, ballots, and subsequent primary services matched. Each station and its peer recorded their respective contacts in both native runs. The orders below are local booking depths. They have no calibration as elapsed times or distances. A sharp post-contact result is reconstructed from the measured input and the strict/quiet decision.

| Depth | Two stations | Sham before → after | Trial before → after | Site with the extra unit |
|---:|---|---|---|---:|
| 32 | 11, 10 | (0,2) → (1,1) | (1,2) → (1,2) | 10 |
| 33 | 10, 13 | (1,0) → (1,0) | (2,0) → (1,1) | 13 |
| 37 | 13, 15 | (0,1) → (0,1) | (1,1) → (1,1) | 13 |
| 38 | 13, 33 | (0,0) → (0,0) | (1,0) → (1,0) | 13 |

The native code ran separately for every originally vacant or double source, replacing that source by a single. It reproduced the untreated archive byte for byte. For each of the 24 perturbations the verifier compared every enrolled seam's reciprocal reports against the predicted changes and retained all 80 released loads. Six disturbances moved and 18 stayed at their prepared source. The first moving source in address order was 1. The case shown above is the only offsite arrival with a single stock in the trial. It also has two later independent bookings at the receiving station. Reference tests use separately prepared copies of the release and a joint comparator after the free window. The listed returns are exact Born probabilities calculated for these added meters. The released archive records the sham, and the changed sharp records come from new native executions. [Executable](experiment.py) · [Native sharp service](../../../coupled/coupled_run.cpp#L132) · [Earlier four-seam trace on Level 202](../../../thermal_probes/material/README.md)

### Why one sharp unit survives each service

For sharp inputs the native service preserves the pair total and leaves its endpoints at most one apart. At even total the balanced result is unique. At odd total its two possible orientations are neighbours of the balanced result at the next even total. Consequently two balanced outputs with totals differing by one must agree at one site and differ by exactly one, of the original sign, at the other. An unaffected encounter receives identical inputs and has the same rule in the two arms. Induction leaves one localized signed difference after each completed contact. The negative case exchanges the two arms. The proof permits any common deterministic resolution of the balanced outputs. Swapping the five-level payloads at a quiet 1,1 contact preserves these sharp predictions. [Formal local result and induction](SharpFlight.lean) · [Earlier repair requirement and its load-descent calculation](../../../../../experiments/joined_seam/SAME_SOURCE_EPOCH.md)

Replace the strict service by an exchange of its two entire stocks. The same guard, routing, endpoint symmetry and total sharp load admit this competing rule. It splits the difference in 5 of the 24 releases. For example, with source 1 the two stations 1 and 25 carried differences +1 and −2 after the control contact at depth 9, retaining the global −1. Localized persistence is therefore falsifiable with these readings. This control changes the sharp update. The earlier quiet 1,1 stock-exchange control changes only internal custody and tests a different claim. [Control outcomes](results.json) · [Quiet-exchange experiment](../FREE_READOUT.md#changing-the-quiet-service)

### Where the initially prepared stock can be recovered

A prepared single in the trial cannot trigger the 0,2 guard with any neighbour. On every input column in this sector the native quiet projection passes the entire staged write. The subsequent undo gives the identity on the stock and its neighbour with any reference present. This was checked for all 49 native input columns. Initially the stock and its five-level reference form a maximally entangled pair independent of the other stations. Every service involving the source restores that pair, and every other service acts on the exterior alone. Thus the source and reference still give a certain Bell return at release. A receiver elsewhere shares a product of the maximally mixed source reference and its own local density matrix. This argument covers the entire primary history. It permits freely generated singlets within the exterior. [Native source calculation](../exact_release.py) · [Spectator-preserving quiet lemma](../WeakRelease.lean) · [Operational reference test](../address_reference/README.md)

Let the remote Bell test accept the original five-level stock–reference pair and reject its complete complement, including vacancy and double. Tracing its Bell projector against the source reference's density matrix I/5 gives the single-load projector divided by 25 at the remote station. The acceptance for an unrelated receiver with single-load probability p is therefore p/25. The replay contracts this projector on all seven receiver levels. A calibrated full stock exchange after the free window would yield acceptance 1 at the chosen receiver. Five of the six displaced differences ended on a vacancy or double in the trial, giving exact acceptance zero. At the remaining arrival, 13 had one newly formed stock, giving acceptance 1/25. The rejection probabilities are respectively 1 and 24/25. Thus transporting sharp load in a paired comparison supplies no transport channel for an unknown source code in this construction.

## A bound on a single compact preparation

Choose a set of source sites and prepare every other station at the same sharp load. On a vacant background, a double can occur only at a site that initially held a double. A strict 2,0 or 0,2 contact consumes it and produces two singles. Further primary contacts restore each single. Consequently every occupied site belongs to the initial source or its immediate neighbours. On a double background the same statement holds after exchanging zero and two. On a single background each exterior single is restored on every contact, so the disturbance stays inside its initial support. These statements hold at completed primary services for any order and any number of them. The graph distance is the number of native gateways. The argument allows arbitrary initial sharp loads inside the chosen source. Transient taps during a staged write and the later commanded terminal delivery have their own observation domains. [Lean support invariants](SharpFlight.lean) · [Staged detectors](../exterior_pair/README.md)

| Single-site preparation | Sources tested | Farthest changed sharp load under v3 | Under strict exchange |
|---|---:|---|---|
| Double on vacant background | 80 | One edge in every run | 31 reached one edge, 49 reached two to five |
| Vacancy on double background | 80 | One edge in every run | 31 reached one edge, 49 reached two to five |
| Vacancy on single background | 80 | Only the source in every run | Only the source in every run |
| Double on single background | 80 | Only the source in every run | Only the source in every run |

These 320 releases checked every enrolled service on the same sphere. A receiver two or more edges from a single-site source recording a nonbackground load in a native extreme-background run would falsify the bound. Real movement of a paired difference through an inhomogeneous material and the one-shell bound agree because they compare different preparations. A different collective excitation in a structured medium would require a measured particle signature travelling with it.

## Row 4 audit and replay

OpenWave asks whether a particle persists under free evolution. A particle at rest can qualify. The official M10 partial mark belongs to Interval Echo, and its prior stability decisions concerned choices guided by the target. Here the new sharp persistence theorem covers every balanced routing choice in its stated class. It does not establish that this differential sharp readout identifies the particle proposed by Reciprocal Seam. The added source-reference comparison excludes identifying the moving sharp difference with its original five-level stock on the primary cut. The existing evidence for a localized weak pair still requires an effective particle identification and an independent basis for the quiet service chosen in that claim. **HOLD for a full-credit package.** [Official test and M10 cell](https://github.com/openwave-labs/openwave/blob/f953600b2d64c5f720f66837e4ff65dc8207f6ad/MODELS.md) · [Existing scientific review](../REVIEW.md) · [Candidate specification](../../../SPEC.md#observable-domain)

From the research repository root, with NumPy, SciPy, SymPy, a C++17 compiler and the registered Lean toolchain, run

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_04.material_flight.experiment --verify
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_04/material_flight/SharpFlight.lean)
```

The experiment builds the existing detector table and verifies its registered digest. An existing copy can be supplied with `--table /path/to/tables.bin`. The sharp counts are exact on this finite class of sources and the stated archive. No physical length or time inference is made from the booking ranks.
