# Particles recorded by Mamenas-Visser observers

Two simulated observers read `000000000000` both when a source was switched off and when it was switched on. With the source on, one observer found a change in the purity at port 4. The other found excess mismatch on exactly the five seams meeting at port 4. Both recovered that address again after 150 native seam services. Their agreed entry for this preparation is **one localized internal excitation at port 4, with zero change in sector count**. [Lot S13 and source-off records](records.json)

For a lookup by a conventional particle name, the comparison runs from photon to neutron and names the measured excitation and closest alternative for each. [Standard Model and nucleon candidates](../particle_search/FIELD_CANDIDATES.md)

## The catalogue

| Entry in the observers’ records | What they can agree on |
| --- | --- |
| **Sector excess** | Against a background of twelve zeros, one port reads 1. The excess is +1 and stays at its original address. |
| **Sector vacancy** | Against a background of twelve ones, one port reads 0. The vacancy is −1 relative to that material. Both signs count sector labels. |
| **Within-sector excitation** | All twelve sector labels match the background. Purity and seam comparisons locate the disturbed port. A pure launch and a mixed launch give different readings. |
| **Interior polarization induced by boundary service** | In level-13 cell 31,807 all twelve labels repeatedly read 0. After service at gateway 8 and the next internal sweep, both readers clicked at interior port 3. A replay holding the gateway turn gave two zero readings. Across 327,184 all-zero cells the readers recorded 163,887 such interior coincidences. [Sphere population and paired intervention](../../mamenas_visser_formation/README.md#what-the-observers-can-identify) |
| **Several sector defects** | The observers retain the addresses. Two marked ports have three possible separations, with 30 adjacent, 30 at distance two and 6 antipodal placements. The full binary catalogue has 96 shapes up to proper rotations. [Geometry](../README.md) · [Stable pairs](../../../candidate_laws/mamenas_visser/openwave/row_04/README.md) |
| **Jointly entangled internal excitation** | Each individual port reads like the uniform reference. On repeated trials, matching the local records identifies the participating ports and certifies a shared phase. Both labs did this for every group size from 2 through 12. [Joined counts](records.json) |
| **Travelling field excitation with a supplied route** | One accepted clock tick after launch, a distant receiver on the three-dimensional chart counted **32,924 arrivals in 262,144 trials** with coherent spatial transfers. Native services gave **0 in 262,144**. Both source-off banks gave zero. [Clock, receiver and Dirac field reconstruction](../../mamenas_visser/CLOCK_FIELD.md#releasing-a-mamenas-visser-defect-in-three-spatial-dimensions) |

These entries describe what repeatable, supplied preparations produce in the instruments. An initially uniform product of $P_b/3$ at all ports stays uniform at every booked contrast. Within a sharp sector the registered step is a local rotation, and a product of local channels, even selected through classical bookings on independent stocks, preserves separability. The free law therefore leaves this source-off material quiet. The catalogue establishes which records survive release and which can be distinguished on these preparations. Spontaneous abundance and the 17 Standard Model species assignments remain open. [Registered law](../../../candidate_laws/mamenas_visser/README.md) · [Species and deciding measurements](../particle_search/README.md#species-and-deciding-measurements)

![Two observers’ mismatch intervals for four one-port preparations, and the phase-tag sums of a coherent triple, a classical triple and shuffled records.](measurements.svg)

## Reading one port against the material

The two labs received 13 anonymous lots, independent source-off reference stocks, and calibrated charts for comparing addresses. At release and after 150 services each lab made three independent SWAP comparisons per seam, with 262,144 trials per comparison. One reader pooled the five local purity readings at each address. The other located the common endpoint of five seams with excess mismatch. They also retained the whole sector word. Eight lots gave persistent excitations, two source-off lots read uniform, and both lots prepared at the resolution limit of 0.08 remained unresolved. A control that erased the internal mode on service was detectable at release and read uniform at the second appointment. [Local experiment and decision rule](local.py)

For a sharp preparation of purity $t$ on a uniform sector-$b$ background, the squared mismatch on each incident seam is $t+1/3$ in the opposite sector and $t-1/3$ in the same sector. Every other seam has zero mismatch. An opposite-sector uniform preparation and a same-sector pure preparation therefore both give $2/3$. The sector word distinguishes them. On the all-zero lot S13 the two measured means after service were **0.6650** and **0.6675**, with simultaneous intervals **[0.6535, 0.6766]** and **[0.6560, 0.6791]**, rounded outwards. The local and joint surveys together have at least 99% simultaneous coverage under the declared independent sampling. [Counts and booking histories](records.json)

Observers can add polarization to a localized sector defect's entry. In a separate blind test one lab used circular references and the other used real axes. Both resolved five settings on the same continuous circular-to-linear family and distinguished a pure ellipse from a mixture with the same polarization reading. A shared directed reference let them also record the sign of circular polarization. [Polarization records and finite reader identity](../particle_search/README.md#what-can-two-observers-infer-from-their-histories)

## What appears when observers match trial numbers

All local booking statistics of the joint source agree with those of the uniform reference. In the terminal experiment each lab first compared coordinate tags on all 66 port pairs to find a group with matching tags. On two fresh sets of 8,192 trials with the same 37-service history, they measured how often all coordinate tags agreed ($p_Z$) and how often the sum of the Fourier-basis tags, modulo three, was $s$ ($p_s$). The observers supplied calibrated launch axes and set their analyzers from the public bookings. Discovery and phase certification used independent trials. [Preparation, analyzers and blind decoder](collective.py)

The two outcome projectors commute. A simultaneous cyclic shift of every local coordinate preserves the subspace of equal coordinate tags. Inside that subspace its phase-$s$ projection has rank one, onto the three-branch coherent preparation $G_s=3^{-1/2}\sum_{j=0}^2 e^{2\pi i s j/3}|j\rangle^{\otimes k}$. The two readings thus bound its fidelity by $p_Z+p_s-1\leq F_s\leq\min(p_Z,p_s)$. Across every split of the group, the three branches on each side are orthogonal and equally weighted. Cauchy–Schwarz bounds $F_s$ by $1/3$ for a product across that split, and convexity gives the same bound for mixtures over different splits. A lower reading above $1/3$ certifies genuine entanglement of the whole enrolled group. A coherent preparation and its dephased counterpart give identical readings on every proper subset. [Machine-checked inequalities](JointWitness.lean) · [Direct projector checks](test_catalogue.py) · [Li, Han and Zhu on local verification of GHZ states](https://arxiv.org/abs/1909.08979)

On lot **G10**, both labs found **ports 4, 10 and 11**. All three coordinate tags agreed on every coordinate trial. The phase tags summed to zero on **8,192 of 8,192** trials in each lab. Shuffling one port’s trial numbers preserved every local count and left **2,716** and **2,753** such sums. A classically aligned triple still agreed on every coordinate trial, but gave **2,757** and **2,816** zero sums. All eleven ideal group sizes had $F_s\geq0.94229$ in both labs. A partially coherent triple also passed, with a common lower bound of **0.540069**. An unread coordinate measurement during service left only the alignment detectable. These observations establish prepared collective excitations. Their size alone gives no elementary species or binding energy. [Both labs and all controls](records.json)

A distant receiver can also respond when the source changes a later public contrast booking. That is a measurable classical signal. For a fixed booking history the native product channel leaves disjoint receiver statistics dependent only on the receiver's own initial marginal. The travelling entry above uses a supplied coherent route and the shared observer clock. [Native transfer proof](../README.md#exact-protection-and-the-transfer-bound) · [Public booking signal](../particle_search/README.md#what-the-public-contrast-can-transmit)

## Read or replay the measurements

Run from the RER root. A lot lookup prints the independent reports followed by the preparation key.

```sh
python -m model.experiments.mamenas_visser_defect_catalogue --inventory
python -m model.experiments.mamenas_visser_defect_catalogue --inventory S13
python -m model.experiments.mamenas_visser_defect_catalogue --inventory G10
python -m model.experiments.mamenas_visser_defect_catalogue.observer_catalogue --check
```
