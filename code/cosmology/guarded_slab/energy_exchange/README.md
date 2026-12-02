# Energy exchange at a common material release

Three local probes begin in contact with three independent reservoirs. A tag triggered by the first change of a separate guarded rail stops each contact on arrival. A probe can register energy 32 or 33 in the native gap units. Its partner supplies or receives exactly the difference. Closed-path transpositions let another observer measure the captured state. The [frozen readout](protocol.json) fixes the collective of three readers, sixteen root opportunities, the three route delays and the apparatus before evaluation. The [port paths, exact output law and launch counts](energy.json) cover 20, 80 and 320 cells. Addresses and service cadence are interventions.

## A heat signal with a measured energy budget

A guarded pair in the blank-memory sector has native generator 32 I + (I−X)/2. After the registered decoder an echo pointer distinguishes its two energy modes. Filter depth b on a fair rail preparation gives lower probability 1/2, upper probability 2^(−b−1), and first-leak probability 2^(−j−1) at filter read j. For either accepted energy label, undoing its decoder returns the corresponding energy eigenstate. Depths two and one give conditional upper fractions c=1/5 for the probe and h=1/3 for its warmer reservoir. These are Gibbs populations at inverse temperatures log 4 and log 2 in inverse gap units. The six assays use separate preparations. Their joint acceptance is (15/32)^3. The [registered thermal-contact experiment](../../../../model/experiments/interval_echo_consensus/refinement_cooling/dimer_band/thermal_contact/README.md) gives the equilibrium criterion including its independent double-gap thermometer.

One fresh native change at a guard rail opens a complete probe-reservoir swap with probability 1/4 at each service. This is a change relative to the previous sharp reading, so successive offers are independent on either initial rail. During transport each traversed contact is addressed in isolation. The nine blank-memory columns of the full π pulse exchange the endpoint loads with the same phase. Walking forward on a path and back along all but its last edge transposes its two endpoints and restores each intermediate register. Applying this operation to both rails swaps entire dimer states, including coherences. A direct port permutation certifies every local contact and intercell relay. Removing the native exchange term yields the identity even at the same exposure. In the paired-contact control the release tag stays active and only the paired swap is parked.

Let T be the root's first switch after arming. It has geometric parameter 1/4. A receiver at delay d in {1,2,3} freezes after T+d services. The delivered bit is its initial probe or reservoir bit according to the parity of the accepted swaps. After n services the odd probability is (1−2^(−n))/2. Conditional on T the three probes are independent, with upper probabilities

    m_d(T) = (c+h)/2 + (c−h) 2^(−T−d)/2.

Hence the covariance at two different owners is (c−h)^2 2^(−d_i−d_j) Var(2^−T)/4. The three unlimited-time energy covariances are 1/48750, 1/97500 and 1/195000 in squared native gap units. The joint third centered moment is −17/848250000 in cubed gap units. These are covariances of probes at different receiving patches. The local contact transfers the heat. The travelling tag synchronizes when the receivers stop exchanging heat. Each pair conserves its total excitation on every realized contact endpoint, including a declined offer. No gravitational stress tensor is inferred from this conservation law.

At equal temperature the full six-body Gibbs law is invariant under every contact. The three arriving energy reports then factorize at each trigger age and after averaging over ages. Independent trigger ages and parked exchanges also eliminate the cross-covariances. Removing the first tag seam leaves three misses. A sharp lower/upper pair supplies a higher-contrast control. The capped distribution keeps the complete six-energy word, with each pair encoded as 2 times the probe bit plus its partner bit, first pair most significant. The rational word probabilities in energy.json are conditional on passing the filters and include the common timeout on that denominator. Multiplication by (15/32)^3 gives original-launch weights. Independent-clock controls retain separate misses at all three receivers.

## From individual launches to a precision test

The [compressed launch archive](energy_counts.npz) retains 131072 original trials per board. Each array has axes (first root change minus one, six initial energy bits, three exchange parities). Within the integers the first probe occupies bit zero, its partner bit one and the other pairs follow in order. Parity gives both recorded final energies from their measured initial values. The JSON retains the first refusal by filter and leak appointment and all common timeouts.

The [precision protocol](precision_protocol.json) records a follow-up check after deriving the signal. An independent [count simulator](precision.py) sends cohorts through each local contact by fresh binomial splits of its integer populations. It starts from the native filter law, draws every successful trigger age and evolves the 64 joint words up to the three individual capture times. Equal independent starts in each bin make this exactly the endpoint count law of independent trajectories. The simulator does not take the predicted endpoint distribution as input. The precision run is one computation of a kernel shared by the validated geometries. Each of three banks contains 2^43 nominal launches. [Counts by age and final word](precision.json) are available on the original denominator.

| Contact setting | Delivered | Covariance 1,2 | Covariance 1,3 | Covariance 2,3 |
| --- | ---: | ---: | ---: | ---: |
| Unequal temperatures | 896890722583 | 0.00002049 | 0.00001039 | 0.00000538 |
| Equal temperatures | 1549825553160 | −0.00000013 | −0.00000010 | −0.00000004 |
| Parked exchange | 896889451970 | 0.00000007 | 0.00000024 | 0.00000012 |

Conditional on the number n delivered in each bank, Hoeffding's inequality and a union bound give the 18 single and joint frequencies a common 99% coverage statement. In each bank the individual half-width is b=sqrt(log(3600)/(2n)). For pair i,j the covariance half-width is b(1+p̂_i+p̂_j)+b². The largest in the unequal-temperature bank is 0.00000327. Splitting the native bank by recorded trigger age gives between-age contributions of 20.50, 10.25 and 5.12 in millionths of a squared gap. The residual within-age contributions are each smaller than 0.27 in those units, in agreement with the conditional independence theorem. All three captures have the root in their causal past. These intervals quantify simulation sampling error. All three means and the pairwise response also follow from the exact capped source law.

## What a completed slice determines

After the third capture the tag is exchanged into a vacant port at a fourth neighbouring owner. Its endpoint echo arms a separate parked clock double there and frees the three sets of detector helpers for energy reads. A stroke transposes whole probe dimers 0 and 1, then 0 and 2, using fixed native routes. The final clock contact exchanges the clock rails. A sharp echo against a vacant reference records its alternating position; the accumulated readings distinguish successive strokes. The active-contact order and exposure are supplied. The triggering arrival and clock changes are observable events. Returning to the original permutation after three strokes is a physical recurrence. A separate six-stroke tomography bank evolves complex native amplitudes and reads position, energy and position after a quarter period. Each of the three prepared directions follows its slot through two returns. With exchange removed the marker reports zero elapsed strokes and the three directions stay at their launch addresses.

Let R be any subset of the three slots. Position and decoded energy at each slot give the two read differences Z and X. The four operators I, X, Z and ZX span the single-slot matrix algebra. Products of these bases span exactly the full 4^|R|-dimensional algebra on R with identity outside. The ring's action is the observed permutation of the registers. Conjugation takes each local matrix on slot i to the same matrix on the new slot. Applying it to the generators therefore gives exactly the evolved regional algebra, preserves inclusions and composes through every finite interval of marker readings. The [Lean proof](../../../../Lean/QFT/MaterialReleaseSlices.lean) verifies this transport and composition for arbitrary finite slot sets and permutations. The [matrix test](test_energy_release.py) checks every region of the material ring and the native source fixes the two local generators. Equal energy distributions on the two sharp rail positions give distinguishable outcomes in the other admitted basis. Omitting a slot also removes its independent matrix factor. This time interface applies to the coherent delivery phase between completed strokes. Inferring irreversible filter outcomes from an earlier energy-only slice would require extra data.

All eight energy words occur in the successful positive-temperature source. For every reported slice count the three addressed readers together receive a known permutation of the full word, so inverse rotation decodes it exactly. Physical radiation species and a scale map to curvature require further source observables.

## Reproduction

From the RER root set OPENBLAS_NUM_THREADS, VECLIB_MAXIMUM_THREADS and OMP_NUM_THREADS to one. The two producers accept an output directory.

```sh
pkg=code/cosmology/guarded_slab/energy_exchange
.venv/bin/python "$pkg/energy_release.py" --out /tmp/oph-energy-release
.venv/bin/python "$pkg/precision.py" --out /tmp/oph-energy-release
.venv/bin/python -m pytest -q "$pkg"
(cd Lean && LEAN_NUM_THREADS=1 lake build +QFT.MaterialReleaseSlices:olean)
```
