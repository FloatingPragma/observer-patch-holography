# Do two intact translations carry a common phase?

**Yes, on a touching three-charge launch after 49 writes.** The terminal sign and position frequencies exclude every mixture of a separate label and an arbitrary pair in the three label-position factors. Both translations are clear of the launch sites. Keeping the same position frequencies while changing the switch supply can erase this witness.

[Enclosures](translated_three.json) · [Word calculation](translated_three.py) · [Independent exchange-sector check](test_translated_three.py)

## 2a · One terminal comparison

Use the [three live stocks and N/P parking](work_order.md#2a--three-live-stocks-from-each-inventory) with entering field −3 in thirds, mobile places 4…449. This is a simulated follow-up on Level 202, radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Holders 1557806667, 1557806666 and 1557806669 at 220…222 release singles **1,2,5** (CCL) or **1,5,2** (CLC). Start just after G. Count seven rounds A…G of [continuing records](../../SPEC.md#which-clock-and-which-order) including every electric wait. Keep alignment, fixed exterior and clock horizon supplied. Make no intermediate reading. All reachable places through G49 lie in 208…231, clear of the ends.

Each label can finish three places left or three right of its own start. Call the eight combinations the panel, of total probability q. The intact translations L and R occupy 217…219 and 223…225 in launch order. The [receipt](translated_three.json) lists the nine holders in path order. After G49 give label 1 at 223 phase ζ=(−12−5i)/13. Measure the plus or minus sign of the involution exchanging those two three-place blocks sitewise. Then read positions. Count **plus and either intact translation** with probability p, scoring all other attempts zero. The block exchange permutes the panel, so the same trials measure q. As in the [translation comparison](../calibration/TRIO.md), compose controlled adjacent booked whole exchanges including their reciprocal writes. The tree fixes the electric readings for each word. Phase calibration, coherent control, erasure of route marks and any detection time and work are separate supplied apparatus.

For amplitudes a,b at L,R before detection, p=|a+ζb|²/2. Thus W=2p−q is twice Re(ζ a* b) less the total probability of the six mixed placements. The formula extends linearly to mixtures. Embed each allowed word in the three distinguishable position factors for 1,2,5, assigning zero to collisions. The panel filter is a product of three two-position projections. The accepted ray (L+conj(ζ)R)/√2 has equal Schmidt weights 1/2 across **each** one-versus-two cut. Consequently p≤q/2 for every product across any such cut, including convex mixtures with changing cuts. This concerns the state entering the supplied terminal comparison. Scattering that correlates all three labels can also pass.

| Launch and switching apparatus | q | p | W per attempt |
|---|---:|---:|---:|
| CCL, ordinary release | .001875256 | .001139058 | +.000402860 |
| CLC, ordinary release | .001547217 | .000016061 | −.001515096 |
| CCL, coherent three-level input below | .001875256 | .000972663 | +.000070069 |
| CCL, same three probabilities incoherently | .001875256 | .000570948 | −.000733359 |

The CCL ordinary release gives L and R probabilities .000516300 and .000625597. Within the projected panel before the sign test, every ensemble decomposition needs at least W/q > 21.48% weight outside the one-plus-pair class, since any component scores at most one. This bound describes the decomposition, with no identification of individual trials.

Each W is an unconditioned mean of scores +1 on acceptance, −1 elsewhere in the panel and zero outside, of variance q−W². Total errors below .00002 each in p and q suffice for the displayed signs. The stop, translations and phase were selected by exploration. The calculation rounds each result to a unique trillionth with 65-digit ball arithmetic. The tests independently recombine the [even and odd colour evolutions](fragment_flight.md).

## 1 · Why three initially populated levels suffice

Compare the ordinary release with the [supplied conserving switch lift](spread_bank.md#how-the-instrument-pays), with one common store, compensated phases and no conditioning on its final level. In rungs of 1/108 radian per record, G has only the empty contact 45–46 on this support. The initial price is 5581 CCL or 5605 CLC. A one-place translation to the right changes the electric price by (−3)²−(−4)²=−7. L and R therefore cost +21 and −21 relative to launch.

Start the store at 12000+{0,42,84} with amplitudes (1,√2,1)/2. Include all levels S−e required by each total S and matching price eigenvalue e. These levels fit in [0,17689] since 0≤e≤445·36+162π<16529 by the cut bound and at most three occupied active contacts. The lift transports each total by the same free evolution. At G49 the store has shifted by minus the word's price change. Tracing it out preserves every word probability and multiplies a* b by the initial coherence sum across level differences 42. Here that factor is 1/√2, and dephasing gives zero.

With only two initially populated levels the modulus is at most 1/2 by positivity, and zero unless they differ by 42. Even optimizing the sign phase gives W≤|a* b|−P(mixed)<−.00016503 on CCL. Three is therefore minimal for this witness under this lift and readout. This counts initially occupied levels, with additional empty levels and an external detector phase reference allowed.

The comparison detects collective translational coherence before any wall return. It gives no trajectory of continuous intact motion, asymptotic binding, dissociation threshold or absolute rest energy. The remaining stocks are parked. It leaves the [OW-04 domain](../row_04/SCOPE.md) and the full OW-13–15 group comparisons separate.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$m.translated_three"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_translated_three"
~~~
