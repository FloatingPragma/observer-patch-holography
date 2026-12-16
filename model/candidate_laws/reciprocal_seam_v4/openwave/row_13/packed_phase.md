# When do the two end bits first reveal a placement phase?

**At count 13.** Through count 12 the entire pair of occupancy reports has
the same distribution if the source erases the phase between placements.
At 13 a sign change between two placements changes the probability of
two occupied reports by more than **650 per million on N** and **200 per
million on P**. The left report alone also detects the change. The right
report alone is insensitive to every placement phase through 13.

[Design and prior observations](packed_phase_design.md) · [Predictions](packed_phase.json) ·
[Native calculation](packed_phase.py) · [Ball arithmetic](verify_packed_phase.py) ·
[Checks](test_packed_phase.py)

## 2a · What the two observers compare

Use the twelve holders of [#1358](https://github.com/FloatingPragma/observer-patch-holography/pull/1358)
and its [packed release](packed_release.md). That experiment guarantees
a joint hit probability at nine. Here the two preparations have the same
placement probabilities. Can the two bits tell them apart?

Keep the [open-tail guide](open_tail.md), Level 202 radius 7,904, release
`20261203-electric-seams-v1`, inherited manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
Keep the faces parked, exterior zero and companion 1557806159 parked as an
upper on N or a lower on P. Number the mobile places 0 through 11. Observer
1557806156 reports the bit at 0 and 1557806862 the bit at 11. Start at
zero before A. Count continuing local records including waits. The
[registered comparisons](../../SPEC.md#the-local-comparison) repeat
A (8,4,0), B (9,3,7,1), C (6,10,2), D (5) in left link indices.

Supply matched release and stop records. Stop each fresh copy once and
commit the two reports before revealing the source setting. Record rejects
separately. Keep every admitted copy, with no intermediate observation or
control. Write L and R for occupied rates and J for two occupied reports
on the same trial. In order 00, 01, 10, 11 the probabilities are

    1−L−R+J, R−J, L−J, J.

Let Pⱼ project onto the occupied block j through j+8, j=0,1,2,3, with
all permitted internal amplitudes and compatible link readings. Supply a
density operator ρ on their direct sum, in either inventory separately.
Compare with Σⱼ PⱼρPⱼ. This dephasing loses only coherence between blocks.
The early conclusion allows entanglement within each block and with an
untouched reference.

## 1 · Why the records must agree through twelve

Before using ordered colours or prefix sums, take a stock and colour
register at each site and a signed integer register on each oriented
link. Its reciprocal reading is the negative. On this larger space the
full exchange swaps the two site labels and sends E to E+q(right)−q(left)
on that link. It permutes the basis and squares to identity. For that link
exponentiate E²/108 + (π/4)(I−S) on each one- or two-element orbit.
This direct sum defines a local unitary even without a flux cutoff.
Inactive links get only exp(−iE²/108). The matching uses disjoint factors,
so their product is the registered exponential, paying each link once.

The translation changes the outgoing flux by the charge change at each
end. The exchanges and phases preserve the Gauss constraint, inventory and
exterior, and the colour swaps preserve the admitted singlet sector.
The physical restriction therefore has the same matrix elements as this
extension. Eliminating the link readings on the path gives a prefix formula
with apparent dependence on remote sites. Cancellation uses the local
extension first.

Pull a terminal effect F back to release as U†FU. Begin with site 0 for L,
11 for R or both for J. Reverse the completed visits. An active unitary
disjoint from the retained registers cancels against its adjoint. Otherwise
include both endpoints and its link. A retained idle phase acts only on its
own link. Disjoint factors within a visit cannot enlarge one another's
support. This construction bounds support from above. It need not find
the smallest support.

| Completed counts | Bonds outside the joint backward support | Bond 5 in right support |
|---|---|---|
| 0 through 8 | include 5 | no |
| 9 and 10 | 5, 6 | no |
| 11 and 12 | 5 | no |
| 13 | none | no |

[backwards](packed_phase.py) traces active and idle factors.
[support](verify_packed_phase.py) instead propagates sets of preceding
bonds forward on site and link registers. In the receipt bit k denotes
bond k. The last masks for L, R and J are 511, 1984 and 2047.
At 13 the joint trace first uses bond 5 on reversing the D of visit 4.

Let Q count occupied sites 0 through 5, including neutral uppers.
The terminal effects commute with Q. Every retained exchange away from
bond 5 preserves Q, and every pure electric phase commutes with it.
Consequently [U†FU,Q]=0 whenever the trace omits that bond. On the four
input blocks Q has distinct values 6,5,4,3. Multiplying the commutator
on the two sides by Pᵢ and Pⱼ gives

    (i−j) Pᵢ U†FU Pⱼ = 0.

Tensoring with the identity preserves this argument. Taking the trace
against ρ proves equality with the dephased input for L, R and J through
12 and for R also at 13. The full joint support at 13 permits a difference.
The following calculation establishes one.

## The two launches and their predictions

Use the [signed parent convention](test_packed_release.py). Place CCUCCDCCD
on N or CCDCCUCCU on P in block j, with three vacancies elsewhere.
C has charge +1, U zero and D −3 in thirds. Enter with 0 on N or −3 on P.
Each placement Bⱼ carries its own cumulative cuts, ending at zero.
Use the normalized product of two colour determinants on positive ranks
1–3 and 4–6 in the same order in every placement.

Supply (B₀+zB₁)/√2, leaving no copy of j. A calibrated π phase on the
occupied alternative at site 0 before A reverses the relative sign up
to global phase. Supply z=±i separately for the quadrature. Dephasing
any of the four preparations gives the equal mixture of B₀ and B₁.
The source and phase operations are assumed. For the two evolved columns
x₀,x₁ and h=⟨x₀|F|x₁⟩ the rate is the mixture rate plus Re(zh).
The plus-minus difference is 2 Re h and the +i minus −i difference is
−2 Im h.

Computed probabilities per admitted launch at count 13, rounded to nine
decimals. The receipt includes both quadratures and all changed laws.

| Inventory and setting | 00 | 01 | 10 | 11 = J | L | R |
|---|---:|---:|---:|---:|---:|---:|
| N + | .011604073 | .050574539 | .250558049 | .687263338 | .937821388 | .737837878 |
| N − | .011766213 | .051256059 | .250395909 | .686581819 | .936977728 | .737837878 |
| N mixture | .011685143 | .050915299 | .250476979 | .686922579 | .937399558 | .737837878 |
| P + | .016093511 | .053500035 | .276723280 | .653683174 | .930406454 | .707183210 |
| P − | .016172169 | .053728117 | .276644621 | .653455092 | .930099713 | .707183210 |
| P mixture | .016132840 | .053614076 | .276683950 | .653569133 | .930253084 | .707183210 |

At nine the four-block coefficients (1,−1,i,−i)/2 give the same J as the
uniform mixture, .47559188097688 on N and .45830212736362 on P. At 13
the signed quadrature differences for J are about .00051289577233 on N
and .00010668802487 on P.

### Enclosed differences at 13

| Contrast p(+) − p(−) | Lower endpoint | Upper endpoint |
|---|---:|---:|
| N joint | .00068151982188 | .00068151982190 |
| P joint | .00022808189297 | .00022808189299 |
| N left | .00084366004085 | .00084366004087 |
| P left | .00030674085237 | .00030674085239 |
| Joint without electric prices, either inventory | .00044018030166 | .00044018030168 |
| N joint contrast with prices minus without | .00024133952020 | .00024133952024 |
| P joint contrast with prices minus without | −.00021209840871 | −.00021209840867 |

Setting g=0 leaves all electric phases. Every occupancy sector is preserved
at every count. Both signs then give (1/2,0,1/2,0) on this pair of blocks.
An orthogonal placement mark also removes the phase contrast when ignored,
while allowing motion. A separate fault would mark stay versus transfer at
each mixed contact. For a fixed string of marks, each mixed transfer swaps
the occupancy bits and every other contact leaves them in place. The
resulting permutation is injective on the allowed initial patterns.
Different placements cannot interfere within a marked history. Ignoring
the marks then sums probabilities and erases the signal.

Setting the electric price to zero everywhere keeps g=π/4 and the link
translations. Relabel U and D, reconstructing the corresponding field.
This bijection intertwines the exchanges and preserves the occupancy
detector. Both inventories give J of .66019393006961 and .65975374976794
for the two signs. Electric prices raise the joint contrast on N and
lower it on P. Exchange alone suffices for sensitivity in this comparison.
Omitting only the incoming phase leaves the active detuning in place and
gives joint contrasts .00046923985175 and .00044028792323 instead.

## How to check the enclosure

The [native route](packed_phase.py) rebuilds the enrolled path with
[motion.route](../../research/common_source/motion.py), uses
[open_tail.extension](open_tail.py) for 55,440 stock words per inventory
and [escape.projection](escape.py) for the five signed components.
[motion.gate](../../research/common_source/motion.py) uses the
[electric block](../../research/contact_price/release.py) with the
incoming electric scalar subtracted from each Hamiltonian column's
two-state problem. Paying the full incoming phase once per visit restores
this scalar and pays every idle link. The four phase arms propagate as
separate columns alongside the sharp launches. Their probabilities and the
compressed effects must agree with the independent route within 10⁻¹⁰
absolute. This tolerance governs numerical comparisons only.

The [independent verifier](verify_packed_phase.py) imports no native or
producer code. It forms determinant columns in the 90 balanced colour words.
Each column has 36 entries of magnitude one. Exact rational elimination
selects five independent columns A, starting with the launch. For each
adjacent permutation T it solves AX=TA and checks both that equality and
XᵀAᵀAX=AᵀA. The physical metric is AᵀA/36. Unit coordinate one represents
the normalized determinant product. Different stock words are orthogonal.

Use sparse stock strings. At dissimilar labels with entering and exchanged
cuts E,E′, set a=E²/108, b=E′²/108, d=(b−a)/2, w²=g²+d². The stay and
move column is

    exp(−i(g+(a+b)/2)) (cos w + i d sin(w)/w, i g sin(w)/w).

Only the active price enters this column. Multiply separately by the idle
phases. Equal C labels require the signed turn (I+X−i(I−X))/2 as well as
their link phase. Other equal labels require that phase alone. Sum amplitudes
at the same output before computing any probability.

Python-flint uses 160-bit complex balls for the entire propagation,
including π, exponentials, all sums, metric products and final projections.
It carries outward errors through every operation. No amplitude truncation
or fitted error allowance enters. For each outcome sum x†(AᵀA/36)x over
its words, with x the two coordinate columns. The sum over all four
outcomes encloses unit normalization to within 10⁻²². The receipt gives
the two diagonal entries and real and imaginary parts of the upper
off-diagonal for each effect. All predicted entries are integer centres
in units of 10⁻¹⁴ with radius one unit. Each entire ball must fit within
that radius. Subtracting two enclosed contrasts costs two units.
Structural fields and integer centres replay exactly. Both routes use
the same source pins and protocol. They use separate bases, gate calculations
and support algorithms. One author implemented both.

## Scope and replay

Assume calibrated launches, correct alignment, no setting leakage and
independent copies. Sum absolute probability errors from preparation,
readout and sampling across both arms. Equal errors strictly below .000325
on N or .000100 on P preserve the joint sign using the target floors.
A prespecified midpoint test against zero halves those budgets to .0001625
and .000050. For a change of contrast sum all four arm errors and compare
with the distance of its interval from zero. No instrument precision or
trial count follows from the numerical enclosure.

These are predictions. The CI Collider at `ea5ed60b0e1f907b39516e0fbf235a18948c94aa`
supports enrollment and journal checks. Its journal tip is a separate
clock. No supported operation was found for coherent displacement with
compatible fields followed by this timed v4 endpoint comparison.
The source pins in the receipt hash local files at
`696b81894a9b5c7c125f27eb91b669ece410c28e`. No mounted archive was hashed.

The early theorem applies to all packed inputs. The late result exhibits
one pair per inventory. It gives no general sensitivity at other stops,
on other schedules or for other instruments. Neither binding energy,
irreversible dissociation nor quark identity follows. OW-13 is Partial,
filing HOLD.

With Python 3.12 and model test dependencies, run from the repository root

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
R=model/candidate_laws/reciprocal_seam_v4/openwave/row_13
M=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
python -B -W error -m "$M.packed_phase" --check
python -B -W error -m "$M.verify_packed_phase" "$R/packed_phase.json"
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true \
  --pyargs "$M.test_packed_phase" "$M.test_packed_release" "$M.test_span_window" "$M.test_open_tail"
~~~

The explicit `--write` mode refuses to replace an existing receipt.
