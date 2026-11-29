# Can the measured electric unit split into two half charges?

**OW-01 is Partial.** Two regional force balances resolve an indivisible unit on the material that drives the cell’s Coulomb clock. Its geometric winding cannot be read. The released texture that does have measurable winding gives the same Coulomb-clock signal as the blank. The two measurements test both directions of the proposed identification on fresh copies of the same respective sources. [Detector records](results.json) · [Winding and source protocol](DESIGN.md) · [Reciprocal material test](MATERIAL_PROTOCOL.md)

## A half-unit mean and two half-unit daughters give different records

After 512 random opportunities each observer captures the returned material on two disjoint groups of six ports. A calibrated external rotor measures signed impulse on each group. Two momentum bins represent a full unit and the intervening bin measures a half. The one-mark source starts on an empty host, and the one-hole source starts on a full host. The entrance sharp read, returned SWAP registers, sector re-preparation and force coupling are parts of the instrument. The same material marker produces the separately measured cell Coulomb response. [Coulomb relay and finite Green implication](../../row_20/comparison_green/README.md) · [Momentum balance](../../observer_metrology/charge/balance.py)

| Source and instrument | North/south mean fractions in two labs, field forward | Frequency of exactly one full deposit across both regions |
| --- | --- | --- |
| One marker, native retained sharp comparison | 0.5000105/0.4999895 and 0.4999953/0.5000047 | Every launch |
| One hole, same read against full host | 0.4999660/0.5000340 and 0.5000079/0.4999921, in hole units | Every launch |
| One marker, independently re-prepared output labels with the same one-site marginals | 0.4999598/0.4999659 and 0.5000515/0.5000601 | 0.09612% and 0.09614% |
| Two known half-strength contacts, one per balance | 0.5/0.5 | Both half bins on every launch |
| Both contacts cut | 0/0 | Both pointers idle |

Each bank contains 1,073,741,824 simulated paired launches. Both stations obtained zero double-half deposits for the retained marker and hole, at both field signs. The simultaneous 99% upper probability in any such bank is \(1.14\times10^{-8}\). The changed return instrument gives the same single-port mean after every offered edge for all 4,096 possible input sector words. Its joint readings include both empty and multiply occupied outputs. Those alternatives distinguish conservation statistically while the intermediate-bin calibration confirms that the detector can resolve two halves. [Complete returned words and Fourier pointer model](material.py) · [Independent checks](test_caps.py)

For the sharp retained comparison the two native SWAP sign projections commute with total sector-marker number. Summing the two output labels on every branch preserves that integer. Starting with one marker, each full regional count is zero or one, and the two counts sum to one on every branch of every finite edge schedule. Complementing all labels gives the hole result with reversed charge. The two-bin local coupling converts this exact material implication to its measured impulse. The exclusion applies to marked material in this specified contact. Fractionally coupled excitations outside that preparation are a separate possibility. [Sharp-comparison identity](../../row_20/comparison_green/ComparisonGreen.lean) · [Source and changed-rule construction](material.py)

The same sharp returned stocks cannot close the geometric-winding test. Five faces meet an isolated marker or hole. Each contains at least one pair of orthogonal sector standards, giving zero cyclic amplitude. This holds for every one of the twelve positions. On the fresh launch and independently drawn word at release, both laboratories found all five of these faces unresolved and all the other faces visible. The largest visibility upper bound for an obstructed face was 0.000319. The uniform stock resolved all twenty. A zero-visibility face has no measurable phase. [Word-conditioned face counts](results.json)

## Splitting the texture with measured winding

Separate the disjoint material near port 0 and its antipode. On each six-port region observe the five polar faces and close its rim against a common linearly polarized stock of direction (2,3,5). The connecting strip contains the other ten original faces and the two oppositely oriented closing caps. Each signed face reading is reused with its appropriate orientation. This gives the exact identity \(w_{\mathrm{whole}}=w_N+w_S+w_{\mathrm{strip}}\). The reference closure is part of the measurement. [Oriented face and support lists](results.json) · [Geometric integer proof](../FaceWinding.lean)

| Source | Closed north | Closed south | Closed connecting strip | Whole |
| --- | ---: | ---: | ---: | ---: |
| Positive circular texture before release | +1 | +1 | 0 | +2 |
| Same preparation after 90 recorded Mamenas–Visser bookings | 0 | 0 | +1 | +1 |
| Same tape with the commutator omitted from the turn | +1 | +1 | 0 | +2 |
| Uniform launch | 0 | 0 | 0 | 0 |

The negative circular preparation reversed every resolved winding. The open five-face polar patches of the positive launch each read 0.5 turns, within 0.00028 in both laboratories. Their closed readings each gave +1. After release each positive whole-cell interval lay inside [0.9963, 1.0035], and both stations assigned the entire unit to the connecting strip for this cut and reference. On the same ninety booked settings the changed rotation left the unit on each closed polar region. This law comparison conditions on the recorded settings. Separate free feedback under the changed rotation can produce a different tape. [All intervals, visibilities and self-SWAP measurements](results.json)

## Which sign can a distant observer measure?

Each complete stop-90 texture entered the sector channel of the OW-20 experiment on fresh copies. The local clocks at ports 0, 1, 8 and 3 all gave a positive-minus-negative potential within \(3.34\times10^{-7}\) of zero. The current difference at seam 1–8 was within \(1.22\times10^{-7}\) of zero. Moving a single sharp marker from port 3 to port 0 gave a potential difference of about 0.25 at port 0, and a current interval across the held seam of [0.0989, 0.1012] across both labs. These units use one marker and the separately measured clock gain. Both winding textures enter this apparatus entirely in the first triplet. Its sector standardization gives them exactly identical downstream laws. [Detector construction](__main__.py) · [Source-current controls](results.json)

The conjugacy also constrains other native protocols. With registered \(Q_p=0\), ordinary rotations, sharp sector projections and sharp SWAP comparisons have real Kraus matrices. With real reference stocks and real effects, every fixed branch of an adaptive experiment is still a real operation. Tensor products, composition, discarding and summing over unrecorded alternatives preserve that property. A branch effect has the same real expectation on any texture and its complex conjugate. Thus any such protocol has identical complete outcome distributions on these two inputs, however many visits it reads. A phase-sensitive reference can distinguish the windings, as the oriented cyclic experiment demonstrates. This statement concerns this class of protocols; it does not constrain every possible electromagnetic instrument. A separate complete-cell theorem also confines every all-input, every-edge conserved Hermitian observable to a function of the stationary sector word. [Real-effect lemma](CapCharge.lean) · [All-input conserved measurements](../../observer_metrology/electron_identity/CellCharge.md)

## The finite gauge premise that would exclude half charges

Write \(q=6Y\), \(m=2T_3\), \(d\) for weak-centre parity, and \(t\) for colour triality. A weak-isospin weight satisfies \(m-d\in2\mathbb Z\). Trivial action of the OPH diagonal gauge element \(h\) gives \(q+3d+2t\in6\mathbb Z\). The electromagnetic charge \(Q=T_3+Y\) therefore obeys

\[
Q+t/3\in\mathbb Z.
\]

This forces integer charge for a colour singlet. For exclusion of an odd half charge at *any* colour triality, the cube of this gauge element alone is sufficient. Trivial action of \(h^3\) makes \(q+d\) even, which implies \(3Q\in\mathbb Z\). A colourless weak singlet of charge one half is an explicit competing construction. It respects \(h^2\) and gives a negative sign for \(h^3\). The Lean proof derives these consequences from the OPH centre character on every weight and checks that counterexample. [Finite exclusion proof](CapCharge.lean) · [OPH centre descent and alternative global forms](../../../../../../Lean/Screen/Z6Descent.lean)

For this inference on the released defects the coupled electromagnetic meter must realize \(Q=T_3+Y\), and all permitted separated daughters must lie in a matter domain on which the stated centre element acts trivially. Demonstrating that premise on a set of generators also suffices if a theorem generates the whole physical daughter domain from them. An interference test of the cube on only a single known electron-like tag leaves the unobserved daughter sectors unconstrained. The registered \(Q_p=0\) cell has six measured response directions; the five-dimensional matter lift has its own source and centre action. The winding texture, calibrated material marker and daughter-selected charged-family tag have distinct source preparations. [Mamenas–Visser gauge measurements](../../../../../experiments/mamenas_visser_family_measurements/gauge_symmetry/README.md) · [Charged-family tag](../../observer_metrology/electron_roles/README.md)

The winding and Coulomb-clock results form one simultaneous 99% counting family. The reciprocal paired-material experiment supplies a second simultaneous 99% family. The two claims taken together have at least 98% coverage by a union bound, conditional on the declared instruments and booked tapes. All trials are simulated. Replay from the RER root.

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_01.separated_caps --check
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_01
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_01/separated_caps/CapCharge.lean)
~~~
