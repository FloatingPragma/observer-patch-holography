# OW-07 · Exchange of two parity-prepared dimers

\[
|d_s\rangle=(|+,-\rangle+s|-,+\rangle)/\sqrt2,\qquad
W_{ab}=64\,\widehat C_{ab}(1,1)=\langle d_a,d_b|F_1F_2|d_a,d_b\rangle
=|\langle d_a|d_b\rangle|^2.
\]

**Scope**: A coherent exchange of two independently prepared two-stock objects on two disjoint native triangular faces. Both laboratories retain sign, herald and vacancy records. Preparations, reference phases and local inverse-turn compensation are supplied. The output includes model probabilities and simulated frequency draws. The row's other alternative is covered by the existing physical full-turn experiment.

## Objects, routes and recorded events

Start from the actual archived level-13, cell-0 port-4 deposited stock. The matched optical source projects onto axial, circular positive and circular negative with probabilities 0.623562736658, 0.188218631671 and 0.188218631671. Use independent returns to supply one of each circular hand for each object, and axial material as the vacancy in each lane. Keep the full 16-pattern optical admission/refusal word. Native retained comparison on each rung supplies its internal SWAP sign \(s\), each equally likely. The two same-sector stocks are genuinely projected into \(d_s\); they are separately prepared at the two distinct rungs, without an inter-object antisymmetry constraint. The first disjoint pair of oriented faces with physical rungs at both endpoints is (0,1,5) and (7,8,6). On each triangle, visit the three seams in the established order (0,2),(0,1),(1,2) in local coordinates. The first two slots initially hold arrivals belonging to the two independent objects, the third an axial vacancy. [Source and measured probabilities](../../row_03/weighed_return/instrument.py) · [Geometry and source checks](../composite_exchange/measure.py)

Self-comparison records need no postselection in this instrument. A crossed SWAP sign gives \(P_s=(I+sF)/2\), followed by either the active native turn or the inactive identity. The measured setting selects a supplied inverse; the composition is the identity for both settings, verified numerically against actual seam blocks on both rungs and all six lane contacts. Therefore one can sum over the fresh self signs without changing the retained crossed map or any downstream measurement. Their probabilities depend on the conditional independent preparations when expanded. All crossed signs remain visible. Each three-sign word has an unnormalized direct and first-vacancy-visit amplitude. A coherent dial \(p\) or \(q\) at the first site temporarily occupied by the vacancy tests one lane's off-diagonal terms without recording position.

At the end a reader resolves the final axial position in each lane. Each admitted trial yields a pair of three-bit sign words and one of \(3\times3\) final positions. For the joint return of both vacancies, weight the observed event by the product of all six signs (\(C_{ab}(p,q)\)). All other sites give weight zero and stay in the counts. Acquire each dial at 0, π/2, π, 3π/2. The signed mean at a single setting is estimated from *all* admitted trials for that setting and parity pair. Fourier-selecting the \((1,1)\) term distinguishes simultaneous crossing and simultaneous parking; a one-lane harmonic would include other alternatives. [Full-count index](inputs.json) · [All terminal counts](counts.json.gz) · [Inherited native pulses](../whole_exchange/exchange.py)

## Derivation and controls

For one lane, let \(U_{0,s}\) and \(U_{1,s}\) denote the parked and first-visited maps on returned-vacancy records for word \(s=(s_1,s_2,s_3)\). Directly expanding the three projectors gives \(U_{0,s}=(I+s_2F)/8\), \(U_{1,s}=s_1s_2s_3F/8\). Therefore
\(\sum_s(\prod_i s_i)U_{0,s}^\dagger U_{1,s}=F/8\).
The four quadratures separate positive and negative frequencies exactly for the possible one-step phases. With two disjoint lanes the joint ordered cross term is \(F_1F_2/64\). Exchanging both constituents swaps the two independently prepared *entire objects*. Its expectation on a product \(\rho_a\otimes\rho_b\) is \(\mathrm{tr}(\rho_a\rho_b)\). The four tested parity pairs are \(+,+\), \(+,-\), \(-,+\), and \(-,-\). Their native coefficients are 1,0,0,1. Both identical-parity cases have a positive whole exchange even though one preparation gives a negative constituent interchange. Leaving both internal parities unfiltered would give the mixture coefficient 1/2.

The computation in **lane_maps** constructs the two branches using real projectors on all 27 modes per triangle. **dimer_pair** applies the parity preparation on the two connectors. **gram_table** keeps every sign pair and terminal axial position of the full two-face amplitude. **tables** applies each phase and the two alternatives. Resolving and publicly recording a first vacancy location kills its inter-branch coherence and gives zero joint coefficient. A symmetric controlled phase π applied **only when both vacancies visit** keeps all single-visit phases and each lane’s calibration but flips the joint observable. This comparison supplies a genuine two-lane phase. Coherent compensation, ancilla control and detector phases enter the observer instrument; none establishes a free fermionic action of the model. The earlier independent single-face transfer test checks routing of the material. This experiment does not contain a separately measured six-stock tagged transfer cohort. [Author implementation](../composite_exchange/measure.py) · [Independent permutation tests](../composite_exchange/test_dimers.py) · [Single-face observed transfer](../coherent_face/README.md)

| Two independent odd dimers | Model coefficient | Lab A simulated real coefficient | Lab B |
| --- | ---: | ---: | ---: |
| Native retained comparison and calibrated inverses | +1 | 0.999759904 | 0.999426962 |
| First vacancy location recorded in one lane | 0 | 0.000331483 | 0.000639742 |
| Symmetric joint phase at simultaneous visits | −1 | −1.001023707 | −0.999771969 |

Each lab uses \(2^{36}\) **simulated** starts per phase pair and arm. Aggregate multinomial sampling preserves every optical flag, each independently posted rung parity, both three-contact sign words and the full terminal vacancy pair. It matches sampling that many independent launches conditioned on the stipulated probabilities. The four-quadrature estimate is unbiased; values just outside ±1 are possible. The joint 99% Hoeffding radii across two laboratories, three arms, four parity pairs and sixteen settings are below 0.03270. Each signed component lies in [−1,1]; eight settings contribute to either quadrature with coefficient 4. Conditioning on the actual heralded denominators preserves the bound. The native positive signs and their changed-law alternatives are well separated at that resolution. [Raw inputs](counts.json.gz) · [Independent offline count reduction](headline.py)

| Choice | How it was chosen | Bearing on interpretation |
| --- | --- | --- |
| Optical modes, two stations, retained comparison and inverse pulses | Earlier sources and transport calibration | External input conditional on successful projections. Its presence is explicit in the particle assignment. |
| Odd/even internal signs | Returned by the same native projection with all four combinations kept | Internal minus is observed per preparation. It does not multiply the whole exchange by −1. |
| Two triangular faces with rungs | First ordered pair satisfying the no-overlap, native-connector condition | Finite geometry fixes the transport path after a target-aware choice of diagnostic. |
| Four-phase settings and joint Fourier component | Chosen for interference of both crossed objects; earlier one-core sign was known | All settings and frequencies retained; the symmetric planted phase and which-way record calibrate sensitivity. |
| Fermionic identity, 2π sign and half turn | No dark sign assigned to material or inferred from an internal pair | Native whole-object and physical rotation signs are positive on the tested sources. |

**Decision.** This rules out an internal odd dimer sign as an explanation of a whole-object fermion sign on the tested native transport. A different particle candidate could obey different statistics. Earlier physical whole-turn comparisons were also positive; an installed doublet gave the negative full turn and the perpendicular half-turn commutator. The necessary native negative full-turn or exchange sign remains open. [Earlier rotation and polar controls](../README.md) · [Official clauses](CLAUSES.md)
