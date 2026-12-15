# Where does the receiver loss go?

**A ten-rung store can receive it.** On a stationary marker, the store's
initial gain slope is π/24 times the pressure at 290. A second reading
with the opposite receiver phase separates this pressure response from
the guide's price change even on moving preparations. This closes a
price balance for a supplied terminal instrument.

[Final rung probabilities](strain_bank.json) · [Calculation](strain_bank.py) ·
[Checks](test_strain_bank.py) · [Receiver](strain_work.md) ·
[Earlier coherent store](../row_13/switch_receiver.md)

## 2a · A comparison of final rung readings

Use 288–291–290–481–483–480 at Level 4, release
`20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
Keep equal charges and the fixed exterior. These are simulated follow-ups.
Count each holder's continuing records including waits until just before A.
Run the [displacement probe](strain_work.md) on fresh copies. Its ordinary
branch serves a=12 and c=34. Its displaced branch moves s from a to b=23,
in either order abc or cba. The receiver's two orientations select these
branches with initial relative phase f. Restore the same active prices
as at entry. All instrument operations occupy supplied terminal slots.

One rung is the independently calibrated odd gap π/2 in angular units per
visit. Use rungs 0 through 9. Choose h uniformly in 1,2,3 and prepare
(|3⟩ + σ |3+h⟩)/√2 with σ=+1 or −1. The initial mean rung is four.
Do not read the rung initially. Count every final result and subtract four
from the mean. Call this gain B(σ,f). The table compares two experiments
on the same preparations. Slopes are reconstructed by the finite
comparisons below. The last column is an actual mean gain in rungs,
averaged over orders, at the supplied half displacement.

| Launch | Pressure from [face readings](strain_overlap.md) | From bank, abc | From bank, cba | B(+,i) at s=1/2 |
| --- | ---: | ---: | ---: | ---: |
| Dephased | 1/6 | 1/6 | 1/6 | .003056 |
| Outer | 1/4 | 1/4 | 1/4 | −.005972 |
| Moving − | 1/2 | 1 | 0 | .028750 |
| Three-colour singlet | 1 | 1 | 1 | −.001667 |

For dephased one obtains **11/3600 rungs** with either order and the
opposite sign with the minus packet. The initial energy distributions
of those packets agree. Mixing the two signs erases the slope. A
finite shift can also change the guide price, so the raw gain at half
displacement need not even have the sign of its initial slope.

## 1 · Exact finite exchange

In rung units take the material and receiver price at entry and exit to be

    H = Pₐ + P_c + P_receiver,

the three commuting odd projectors on disjoint pairs. The unused active
45 at the B origin has unchanged price and can be omitted there. Denote
the four spectral projectors of H by Eⱼ. Let U be the target controlled
probe. In total-price sector t from 3 through 9 identify any input ψ with

    Jₜ ψ = Σⱼ Eⱼ ψ ⊗ |t−j⟩.

All four rungs exist. This is a unitary identification onto the whole
sector. Apply Jₜ U Jₜ† there and identity in every other sector. The
resulting operation preserves the total price exactly and covers every
input rung 3 through 6 for arbitrary colours. This construction supplies
one joint unitary. It requires coherent control of the material, receiver
and ladder. There is no claim of a free implementation by local turns.

Let Δ(X)=Σⱼ Eⱼ X Eⱼ. For a normalized input ρ of material and receiver,
the actual final mean of any observable commuting with H equals its mean
after U on the input

    Dσ(ρ) = Δ(ρ) + σ [ρ−Δ(ρ)]/6.

Indeed interference of price blocks j,k in a given output price sector
gets the overlap of the packet with its translate by j−k. It is one on
the diagonal. For each nonzero gap 1,2,3 in magnitude, exactly one of the
three h choices contributes σ/2. This proves the formula including
degenerate levels. The initial mean of H is unchanged. Conservation
therefore gives B(σ,f)=tr[(H−U†HU)Dσ(ρ)].

At zero displacement U is the ordinary visit with no receiver coupling.
It commutes with H. The derivative of the debit on Δ(ρ) is zero by
the trace of a commutator. The plus packet consequently gives exactly
**one sixth of the ideal debit slope** for any input. The receiver price
loss in rungs has derivative G/2 at f=i, with G the corresponding order's
[exchange derivative](strain_work.md). The guide price derivative vanishes
for inputs commuting with Pₐ+P_c, including the stationary markers.
Averaging orders gives S/12 rungs or πS/24 angular units. Reversing f
changes the sign of the receiver term while the ideal material response
is unchanged after tracing over the receiver. This separation works on
arbitrary inputs.

## Recovering the response from native gate settings

The finite calibrated estimate of the ideal debit is

    L(f) = [7 B(+,f) − 5 B(−,f)]/2.

This inverts the two mixtures above, retaining both their diagonal mean
and their coherence contrast. It is a signed estimate across trials.
The actual store gain on one setting is B. Since the two branches are
selected by orthogonal receiver orientations, the guide debit cancels
in the difference

    X_f = Re f + L(f) − L(−f).

This predicts the original receiver's terminal swap sign from ladder
readings alone. Use the same [finite interpolation](strain_work.md) with
s=1 and the whole-swap control on both a and b. For each order compute

    G = X_i(1) + [1−X_1(whole)−X_i(whole)]/2.

Those comparisons use native turns within the controlled probe. The
supplied half shift is held out. If each mean rung has absolute error
ε, the worst error on G is 24ε. Below 1/576 per mean the dephased and
outer slopes separate. This assumes exact packet calibration, coherent
routing and the same affine scattering coordinate. The stored rounding
to trillionths costs at most 2.25 × 10⁻¹¹ per mean.

## A held prediction from one visit and two shared records

Apply the same controller to the [shared pointer](../row_19/shared_pointer.md)
preparations. Just before A, holders 291 and 481 write the sum or
difference question using coherent trit pointers. Pool all answers r,s.
Here Δ means the difference protocol minus the sum protocol. The contrast
in the probability of r+s=0 modulo three is 28/73−1/3 = 11/219.

On fresh copies the [one-visit trials](../row_27/collision_phase.md)
give two rotated odd rates L,R from the fringe amplitudes, and an initial
match comparison gives d. The relative collision phase stays π/2.
The pressure S=L+R−d changes by **11/292**. This is the longitudinal
momentum current averaged across the two faces at 290. Its identification
with a derivative of physical geometry remains open.

Keep the plus bank packet. Choose the two route orders with equal
probability and let B now include that averaging. Subtract the gains for
opposite receiver phases before taking the slope,

    C = d [B(+,i) − B(+,−i)] / dt at t=0.

Here t denotes the displacement. The material part cancels even on a moving preparation. The two
opposite receiver contributions ±S/2 and the factor 1/6 from the packet
give C=S/6. Thus the coherent preparation predicts

    ΔC = 11/1752 rungs = ΔPr(r+s=0)/8 rungs,
    (π/2) ΔC = 11π/3504 in angular price units.

**Check directly with the ladder.** No odd probabilities or receiver
prices enter the new histograms. Holders 288 and 480 wait. The calculation
uses the four intervening holders' marginal, with the pointer operations
on the first and third. Count every terminal rung, including zero. Four
supplied settings 1/4,1/2,3/4,1 suffice without small-step differencing.
In the [interpolation](strain_work.md) the controlled operation has
quadratic numerator over 1+i−t(1−t), also after the sector embeddings.
So F(t)=[1+(1−t(1−t))²]B(t) has degree at most four, with F(0)=0.
The exact initial slope is

    B′(0) = 8 F(1/4) − 6 F(1/2) + (8/3) F(3/4) − F(1)/2.

| Question | S from one visit | B′(+,i) | B′(+,−i) | C from rung histograms |
| --- | ---: | ---: | ---: | ---: |
| Sum | 17/73 | .01358447 | −.02522831 | .03881279 |
| Difference | 79/292 | .01894977 | −.02614155 | .04509132 |

The full displacement alone gives **−.00045662** for the contrast of the
two gain differences, opposite to the initial slope contrast. The absolute
coefficients on the four raw gains sum to 337/12. An absolute error
below .00005 per mean rung resolves the slope contrast under the stated
calibration. This does not include unknown displacement errors.

A classical mixture of the initial trit pointers preserves both pointer
tables. After pooling, both questions now give the very same material
preparation and C=.04509132 on each. The contrast is zero. Alternatively
mixing the two bank packet signs removes the slope on each input while
preserving all initial bank frequencies. The factor 1/8 is specific to
the coherent record operation and this bank and receiver calibration.

**2b · Limit.** This is an endpoint balance for the restored active
contacts, receiver and a supplied finite controller. It prices neither
preparation nor restoration of the controller. Identifying the measured
exchange coordinate with proper longitudinal strain and showing that
the process supplies such a controller remain open. No mechanical mass
or gravitational coupling follows here.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.strain_bank"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_strain_bank"
~~~
