# Two local pointers and a shared entanglement record

The collider figures on this page use the commissioned source at the archived revision. Reproducing them requires the original LDC fixtures, pulse settings and detectors. The electric release requires new receiver records on its flux-carrying seams. [Current preparation and readout](../../coupled/ELECTRIC_READERS.md)

A commissioned weak-code detector at each end of a Level 202 transfer records one local setting and one click per herald. The same joined click records give a CHSH magnitude of **2.8153** or **2.8275** in the two independent acquisition orders. Removing coherence while retaining the same local outcomes and equal-\(Z\) anticorrelation gives **1.4096** or **1.4220**. These are observer records in a finite simulation with supplied local instruments. No spacelike separation, native Bell violation, or physical weak-axis calibration follows from the archived wiring. [Receipt and counts](observer-entanglement-suite.json) · [Replay](observer_entanglement_suite.py)

## Book the pair and keep separate ledgers

Use the registered formation on Level 202 footprint 4293383343. Observer A retains the supplier's weak component at station 1431127797 port 2. Observer B captures the mobile component at station 1431127802 port 3. The replay reads the two weak amplitudes in each registered strict-write branch. They give the same spin singlet for either branch. A label-insensitive capture is admitted at exchange exposure 12 before either detector setting is booked. The independently recomputed capture probability is 0.1525374 on the commissioned 24-port guide. Record every missed capture and keep all heralded detector outcomes. The source, guide and capture come from the tag and recoil booking (recorded LDC path `science/TAGGED_RECOIL_JOIN.md`). The archived observer histories do not contain these Bell detector trials.

The local settings are independent draws. A chooses \(Z\) or \(X\), and B chooses \((Z+X)/\sqrt 2\) or \((Z-X)/\sqrt 2\). Each instrument uses its own rotation followed by one two-outcome weak-code pointer. No measurement jointly recombines the stocks. The coherent and dephased preparations have the same single-site reduced density and predict opposite outcomes in a comparison where both choose \(Z\). The dephased preparation removes only the off-diagonal terms in the sharp weak-code basis. Thus equal-\(Z\) outcomes and unconditioned local counts alone do not distinguish the two.

A packet contains a trial identifier, local setting and local click. A and B cannot form a conditional report indexed by the other setting or click from their own packets. Each later receives copies in an independent permutation of delivery order. Both observers reconstruct exactly the same table by joining on the trial identifier, and marginalizing that table returns the original local counts. Copying a packet neither remeasures a stock nor changes a click.

## What the observers can compare

Each row starts 524,288 preparations. Counts use every herald; CHSH uses \(\left|E_{00}+E_{01}+E_{10}-E_{11}\right|\) computed from the joined records. The intervals propagate a simultaneous 99% Hoeffding bound, conditional on the per-setting sample counts.

| Preparation | Local-instrument factorization order | Heralds | CHSH magnitude | 99% interval |
|---|---|---:|---:|---:|
| Coherent | A first | 79,538 | 2.8153 | [2.6832, 2.9474] |
| Coherent | B first | 79,642 | 2.8275 | [2.6955, 2.9595] |
| Dephased | A first | 79,499 | 1.4096 | [1.2775, 1.5417] |
| Dephased | B first | 79,886 | 1.4220 | [1.2902, 1.5538] |

The simulation uses two factorizations of one probability law. The two different-site projectors commute and both sequential probability calculations agree for every choice and outcome. Their single-site marginals are exactly one half. The observed difference in a fixed local click rate upon separating the two remote settings is below 0.8 percentage points in every bank. None resolves a change against its sampling interval. The absolute CHSH bound 2 for local preassignments follows because for each assignment \(a_0(b_0+b_1)+a_1(b_0-b_1)=\pm 2\), and averaging preserves the bound. The trace calculation is checked against \(-\cos(\theta_A-\theta_B)\) for the singlet and \(-\cos\theta_A\cos\theta_B\) after dephasing. The simulation tests the commissioned instruments and record protocol implementing those probabilities.

Before receiving A's packet, B's plus rate on setting 0 is **49.83% and 49.63%** in the coherent banks. After receipt, B selects the entries where A used \(X\) and recorded plus. In that subset B's plus rate is **14.79% and 14.88%**, with about 2.34 percentage points of simultaneous sampling allowance. The identical partition of the dephased control gives **50.66% and 49.62%**. The conditional comparison distinguishes preparations that are indistinguishable by these unconditioned local readouts. The record partition does not alter B's click or furnish a signal before the copy arrives. This separates phase-sensitive joint evidence from the one-pointer conditioning comparison in the observer state pilot (recorded LDC path `science/OBSERVER_STATE_POINTER.md`).

Run from RER.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B \
  -m model.candidate_laws.reciprocal_seam.particles.standard_model.observer_entanglement_suite --verify
~~~
