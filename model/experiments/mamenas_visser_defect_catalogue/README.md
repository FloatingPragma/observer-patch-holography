# Protected sector defects under the Mamenas-Visser law

An observer reads one of two orthogonal sector labels at each port of the 12-port cell. All **4,096 labelled words** survive every booked seam service. They give **96 shapes** after identifying charts related by a proper rotation. A single exceptional port keeps its address. On the same addressed seam a single Interval Echo load has a receiver arrival probability of $1/2$ at its half-exchange exposure. [Complete catalogue and recorded controls](catalogue.json) · [Registered Mamenas-Visser law](../../candidate_laws/mamenas_visser/README.md)

Observers also find excitations when every sector label matches the source-off material. Two independent readers located the same disturbed port after 150 services. Matching trial records across ports let them certify jointly entangled preparations spanning 2 through 12 ports. The particle catalogue gives the agreed entries, their measurements and the apparatus needed for a travelling track. [What particles the observers record](observer_catalogue/README.md)

The corresponding physical candidates include a two-triplet colour octet and neutral and positive three-triplet faces. The full list includes each elementary target, its conjugate channel and the neutron and proton. [Candidate by particle name](particle_search/FIELD_CANDIDATES.md)

## Which shapes can observers distinguish?

The local projective read gives 0 on the first triplet and 1 on the second. The catalogue records the representative word in ports 0 through 11, orbit size, number of second-sector ports, connected components of each sector and number of unlike seams. Two calibrated charts that retain the addresses can compare the whole word. The 60 proper rotations fix 4,096 words for the identity, 64 each for fifteen rotations and 16 each for forty-four. The average is 96, and direct enumeration partitions all 4,096 words into those orbits. [Enumeration](__main__.py)

For hidden source orientation, each of the 60 rotations is represented equally. A reader can choose the addressed ports and compare the joint outcome histogram across those copies. For every set $A$ of selected ports the program counts $\Pr(1\text{ at every port in }A)$ in sixtieths. Inclusion and exclusion give every outcome probability on those ports from the counts for subsets of $A$. One representative per proper rotation of each aperture suffices.

| Maximum jointly read ports | Distinct record classes | Shapes identified individually |
| --- | --- | --- |
| 1 | 13 | 4 |
| 2 | 64 | 44 |
| 3 | 82 | 68 |
| 4 | 96 | 96 |

For example, words `111010000000` and `110110000000` agree on every aperture through three ports. The joint outcome `1111` appears on ports $(0,1,2,4)$ on two of 60 orientations of the first word and on zero of the second. A rotated observer on $(1,0,3,6)$ reads the same two counts. The four-port bound concerns repeated sources with hidden orientation and a choice of apertures. [Two-chart outcome histograms](catalogue.json)

With uniform preparations $P_0/3$ and $P_1/3$, each unlike seam contributes $2/3$ to the sum of squared Hilbert–Schmidt contrasts. The two exceptional ports on $(0,2)$ and on $(0,3)$ have distances two and three and both give $20/3$ on this sum. Both charts identify their original word on all 65,536 simulated trials per preparation after eight sweeps of the 30 seams. The distance is read from the two retained addresses and the cell's incidence. [Distance and retained-word records](catalogue.json)

## Exact protection and the transfer bound

Fix the declared two triplets and the registered channel at a booked real contrast $s$. Each $D_p$ is block diagonal, so $\Gamma$, $\Delta$ and $W_s$ preserve both sectors. For the Kraus outcome $j$,

$$
K_j^\dagger P_b K_j
=P_j W_s^\dagger P_b W_s P_j
=\delta_{jb}P_b .
$$

Summing over local outcomes fixes $P_b$. The seam applies the product channel on the two addressed ports, so its unobserved dual fixes every joint word projector $\bigotimes_p P_{w_p}$. Every sequence of these steps preserves the joint sector probabilities on any input, including correlations among ports. A sharp word has a single possible reread on every positive-probability branch. The replay checks the displayed local identity separately for each Kraus outcome in both directions of every seam at five contrasts. For the additional model with arbitrary endpoint swaps, only four shapes remain protected. A connected carrier's seam swaps generate all port permutations, and the four protected shapes are the two uniform words and the two one-exception shapes. [Kraus audit and swap counts](catalogue.json)

The two sector projectors span the common fixed one-port effect space across all booked contrasts and all incident seams. At $s=0$ the dual is pinching, which forces a common fixed effect to be block diagonal. Differentiating its fixed-effect identity at $s=0$ gives $[\Gamma,A]=0$ within each block. The axes in a block are proportional to $v_p+v_q$ or their Galois conjugates. Two distinct neighbours of $p$ give nonparallel axes. Their sums have the same nonzero dot product with $v_p$, so proportionality would identify the neighbours. The dot product identities hold in the conjugate coordinates as well. Commutators of the rotations about the two axes generate all three rotation axes. An effect commuting with all coordinate half turns is diagonal in those axes, and commuting with the quarter turns makes the three diagonal entries equal. This leaves one scalar per triplet. The numerical intersection of the dual fixed spaces at $s=0$ and $s=1/4$ has dimension two at every port. [Fixed-effect kernel check](catalogue.json)

For a fixed booking transcript the same product structure also limits transport within each triplet. Composition gives a product of one-port channels, with one ordered product at each port. A receiver's reduced output is its own channel applied to its own input marginal. Thus two launch operations at a disjoint port yield exactly the same receiver probabilities when the receiver marginal and the transcript are held fixed. This applies to correlated inputs. A change to the booking transcript can itself carry a classical message.

## Address and phase comparisons

On ordered seam $(0,1)$ the Mamenas-Visser launch has one exceptional sector at port 0 and records $\Phi=2/3$ from the two prepared uniform sector references. In the Interval Echo comparison the same ports carry one load at port 0 and an empty receiver. The half-exchange contact uses the registered blank-memory seam at $\pi/2$ in Interval Echo units. The replay verifies that its reduced contact comes from the full native seam operator. The terminal event requires the exception to leave the source and appear at the receiver.

| Booked operation | Exact arrival probability | Receiver arrivals out of 65,536 |
| --- | --- | --- |
| Mamenas-Visser seam | 0 | 0 |
| Same seam followed by a probabilistic swap | $1/4$ | 16,381 |
| Interval Echo half exchange | $1/2$ | 32,790 |

For the phase comparison both source choices occupy the first triplet. They superpose the same two generator modes with opposite signs. The receiver is uniform on that triplet. Both bookings have $\Phi=2/3$, so the choice of phase carries no information in the contrast. A quadrature reader at the source clicks with probabilities **0.716715** and **0.283285**. The same reader at the receiver clicks with probability **$1/3$** for either launch, with counts 21,883 and 21,683. The $1/4$ swap control exposes the phase at the receiver, with 28,171 and 21,008 clicks. The graph, label projectors, launch pair and readout are common to the native and swap tests. [All terminal outcomes](catalogue.json)

The shift and phase controls distinguish preservation of a shape from transfer of its address or its internal phase. The Interval Echo census has 9,099 ternary shapes, of which nine are protected under arbitrary load exchanges. Its one-exception shape can travel. The Mamenas-Visser census tests its two-sector alphabet on the same carrier. [Interval Echo catalogue](../interval_echo_defect_catalogue/README.md)

## What can a particle receiver identify?

When the source label is hidden, two observers independently recover a persistent one-port defect and its internal polarization from their comparison records. The two readouts resolve five settings along a continuous family. Both distinguish a coherent polarization from a mixture and identify the empty control. A shared directed reference also lets them report the sign of circular polarization. [Blind observer catalogue](particle_search/README.md#what-can-two-observers-infer-from-their-histories) · [Recorded histories](particle_search/observer_histories.json)

The comparison covers all 17 Standard Model types, their conjugate channels and eight colour directions. One single-seam triplet gives a measured spacing ratio of 1.991 against 16.895 for the charged leptons. The clocked release distinguishes a sharp sector exception from an internal excitation that can travel when a coherent spatial link is supplied. [Species table](particle_search/README.md) · [Field release](../mamenas_visser/CLOCK_FIELD.md#releasing-a-mamenas-visser-defect-in-three-spatial-dimensions) · [Comparison figure](elementary_candidates.svg)

## Replay

```sh
python -m model.experiments.mamenas_visser_defect_catalogue --check
python -m model.experiments.mamenas_visser_defect_catalogue --word 101000000000
python -m model.experiments.mamenas_visser_defect_catalogue --inventory
python -m model.experiments.mamenas_visser_defect_catalogue --inventory G10
python -m model.experiments.mamenas_visser_defect_catalogue --elementary
python -m model.experiments.mamenas_visser_defect_catalogue --histories
python -m model.experiments.mamenas_visser_defect_catalogue.particle_search.observer_histories --check
python -m model.experiments.mamenas_visser_defect_catalogue --particle electron
python -m pytest -q -W error model/experiments/mamenas_visser_defect_catalogue
```
