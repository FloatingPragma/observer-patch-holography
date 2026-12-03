# Weighing two quark-like charges with a common colour spectator

The collider figures on this page use the commissioned source at the archived revision. Reproducing them requires the original LDC fixtures, pulse settings and detectors. The electric release requires new receiver records on its flux-carrying seams. [Current preparation and readout](../../coupled/ELECTRIC_READERS.md)

A simulated detector weighed four colour-singlet preparations on the same twelve-port ring. Each combined a candidate carrying $+2/3$ or $-1/3$ with the same one-colour spectator carrying $+1/3$. In the weak doublet the two assemblies have exactly the same spectrum. In the weak singlets the down-type assembly has a lower zero-momentum energy. The measured down/up energy ratio is **0.95117** for the singlets and **0.99983** for the doublets. These dimensionless comparisons use a common vacant zero and weigh the entire prepared assembly. [Detector counts and uncertainties](quark-spectroscopy.json) · [Executable experiment](quark_spectroscopy.py) · [Prior charge, colour-centre and Casimir readings](QUARKS.md)

| Candidate code charge | Weak preparation | Whole charge | Lowest $K=0$ line | Detector energy |
|---|---|---:|---:|---:|
| $+2/3$ | Singlet, no weak stock | $+1$ | 18.96774194 | 18.96996 |
| $-1/3$ | Singlet, upper and lower weak stocks in their determinant | $0$ | 18.04236322 | 18.04362 |
| $+2/3$ | Doublet, upper weak stock | $+1$ | 18.26237374 | 18.26102 |
| $-1/3$ | Doublet, lower weak stock | $0$ | 18.26237374 | 18.25794 |

All energies are in native exchange-generator units. The empty chamber returned zero and the single-spectator control returned 16.00472 for a line of 16. The shared simultaneous 99% energy radius is 0.01840, rounded up. On these same simulated counts the singlet down-minus-up difference is $-0.92634$ with interval $[-0.96312,-0.88955]$, and the whole-energy ratio has interval $[0.94927,0.95307]$. The doublet difference is $-0.00308$ with interval $[-0.03987,0.03370]$, and the ratio has interval $[0.99781,1.00185]$. Intervals here are rounded outwards. [Raw counts, seed and full precision](quark-spectroscopy.json)

## What the observers compared

The Level 202 fixture 4,293,383,343 supplies the booked birth partner 1,431,127,797. The original formation also names a different receiving observer, 1,431,127,787. This experiment prepares fresh stocks at the booked partner on the twelve-port cycle starting at its gateway 3. The first three ports are 3, 9 and 8. Port 3 supplies the colour spectator and ports 9 and 8 supply the candidate’s antisymmetric pair. Coupling the three colours into their determinant gives a colour singlet. Subsequent ports 6 and 7 carry any weak stocks. All other ports start vacant. Only the twelve cycle links are active. [Source chart and charged preparations](quark-channels.json) · [Chamber and vacancy calibration](https://github.com/muellerberndt/large-defect-collider/blob/65227738cf94125d9d795f996941efe260d80925/science/conjugate_energy_bound.py)

The preparation selects the lowest translation-invariant line on the ring. An ideal spectral filter on the localized source has acceptance probabilities of 8.3160% for the three colours alone, 0.6084% with one weak stock, and 0.01920% with two. The simulated detector cohorts start after this selection. Each observer chooses a ring seam uniformly. One cohort reads whether its two ends disagree on occupancy. A second cohort reads the swap-odd projector. Each uses $2^{27}$ accepted replicas. Multiplying their respective observed frequencies by 96 and 12 and adding gives the energy of the filtered mode. The same instrument weighs the vacuum and the single colour spectator. [Preparation, conditional sampling, eigenmode and calibration](quark_spectroscopy.py) · [Independent literal-stock solver](https://github.com/muellerberndt/large-defect-collider/blob/65227738cf94125d9d795f996941efe260d80925/science/quark_spectroscopy_check.py)

Interchanging the upper and lower weak labels at every port commutes with each vacancy-contrast measurement, each whole-stock swap and translation. It sends the prepared up-doublet source to the down-doublet source with the spectator fixed. Thus every energy line and its source weight agree, at every momentum, for those two preparations. The simulated counts test this equality at zero momentum. In the weak-singlet comparison the selected preparations contain different numbers of weak stocks. Their measured splitting establishes that the detector can resolve a difference with the same spectator and exchange-generator calibration. [Independent weak-partner pulse](WEAK_PARTNERS.md) · [Gauge constraint on invariant masses](GAUGE_AND_MASS.md)

## What can be assigned

The four readings identify whole-assembly energies for the two registered charge classes, with the weak preparation specified. Writing an energy for candidate $x$ and spectator $s$ as $E_{xs}=m_x+m_s+B_{xs}$ exhibits the remaining ambiguity. Even with the spectator's own line measured, changing $m_x$ by an arbitrary amount and changing the candidate-dependent binding term $B_{xs}$ by its opposite preserves all four readings. None of the measured energies distinguishes up, charm and top within their common charge class, or down, strange and bottom within theirs.

The same localized colour determinant also admits a one-colour candidate at port 3 and a two-colour spectator at ports 9 and 8. Assign the weak stocks to that one-colour candidate and its two charge groups become $+1/3$ and $-2/3$. This reinterpretation leaves the prepared total and the whole-energy reader identical. A flavour-sensitive receiver or a theorem fixing the candidate-dependent binding energies on these same preparations would add an independent constraint. [Three colour components per native charge class](QUARKS.md)

From the RER root, replay the experiment with

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -m model.candidate_laws.reciprocal_seam.particles.standard_model.quark_spectroscopy --verify
~~~
