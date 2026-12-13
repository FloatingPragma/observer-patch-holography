# Does the persistent pair cost less than two separated signals?

**Yes for the two high-branch packets used in the collision comparison. A phase change to those packets reverses the ordering.** The same exchange-sign readings distinguish all three preparations over **any 32 consecutive sweeps**, including after reflections. Their infinite-time means have the following bounds in radians per sweep. The bounds include all three kicks, with no selection of positions, outcomes or centre velocity.

| Two upper reports | Conserved duration mean | First 32 sweeps at zero kick | Within four links at count 160 |
|---|---:|---:|---:|
| [Persistent pair](walls.md) | 2.393 to 2.628 | 2.51119 | .998415 |
| [Separated high packets](../rest_reference/packet_clock.md) | >4.932 | 6.26389 | .001489 |
| Same separated launch with alternating signs | <.088 | .04203 | .014238 |

[Simulated comparisons](pair_work.json) · [Calculation](pair_work.py) · [Independent checks](test_pair_work.py)

## What the holders read

Use the same Level 4 guide of 200 holders from 4174 to 175, seed 2026120113, release 20261203-electric-seams-v1, manifest SHA-256 c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6. The archive supplies the priorities. These are simulated follow-ups with two neutral uppers, vacancies elsewhere, zero field and fixed exterior. Each holder counts continuing records including waits. Five matched counts make a sweep U.

In the [aligned chart](../calibration/INVARIANT.md) prepare the original compact pulse at 100 or the [actual ordered product](../rest_reference/passage.py) of pulses centred at 84 and 116. Both use width .034. For the control multiply the product by (−1)^(x+y) on addresses x<y. On each of the three preparations apply the [same impulse](../row_02/packet_kick.md) of 0 or ±.06. Apply the inverse prefix before release. The control preserves every launch address probability **before the inverse prefix** and the two-site translation overlap, since translating both addresses leaves the sign fixed. The two packets need not travel at identical speeds. Zero kick denotes the finite pulse, without an assumption of perfectly sharp momentum.

On separate copies stopped just before visits read the odd sign under each scheduled swap Sⱼ. Sum the odd probabilities over the sweep and multiply by 2g, g=π/4. Equivalently choose one of the 199 contacts uniformly and multiply its odd rate by 398g. Use a fresh copy and a fresh terminal selection each time. Use [independent bridge calibration](../local_energy/BRANCH.md) for the common exchange generator within that family. No fitted coefficient, joint sign measurement or change of the actual duration enters. A fixed price per upper cancels. This measures the response to varying all durations in the source action. Converting it to transferable work, a sweep logarithm or physical rest energy needs another premise.

## Why finite windows suffice on the actual calendar

Write A for the even turns and B for the odd ones. Let V=BA and F be the 11-layer prefix of 664 turns from [the two-wall proof](walls.md). For each circuit C let

    D_C = i C† ∂d C,       Tⱼ(d) = exp[−i d g (I−Sⱼ)],       d=1.

The product rule adds exactly the pre-visit expectations above. The prefix identity FU=VF follows by commuting disjoint turns, so it holds as d varies. Differentiating gives

    D_U = F† D_V F + D_F − U† D_F U.

Each matching can give at most two odd answers because there are only two uppers. Thus 0 ≤ D_F ≤ 11π I. Averaging over m sweeps starting at any complete stop telescopes the last difference to at most 11π/m in absolute mean. For m=32 two such errors still leave **more than .14 radians per sweep** between neighbouring classes. A uniform absolute error below .0002 per mean odd probability costs less than .063 per class.

In the infinite average the boundary term vanishes. Equivalently the [conserved duration observable](../consensus/lapse.md#the-finite-action-and-a-conserved-part-of-its-derivative) retains the equal-eigenphase blocks of D_U. This is a statement about means, including for mixtures. The instantaneous raw price can vary. The aligned price of each sweep is g times the expectation of H=Σⱼ(I−Sⱼ) on y just after A, since each layer preserves its own signs.

## Bounds for every aligned sweep

**Compact.** Use the twenty exact reflected modes M and coefficients c from [the finite guide](walls.md#turning-a-finite-launch-into-a-lifetime-bound). At sweep k the prediction at the midpoint uses AM with coefficients λⱼᵏ cⱼ and norm residual at most r. Form G=(AM)†(H−4I)(AM). The mean of H differs from 4+Σ Gⱼⱼ |cⱼ|² by at most

    Σ_{i≠j} |Gᵢⱼ cᵢ cⱼ| + 4r(2+r).

Indeed 0 ≤ H ≤ 8I by the two matching bounds. The off-diagonal sum stays below .000185. The replay adds .0001 launch tolerance and .00001 numerical allowance to r, and .00001 to the price bound before multiplying by g. These cover the [column and dot-product errors](walls.md#numerical-allowances) with Σ|cⱼ|<5 and ‖H−4I‖≤4. This argument takes no approximate eigenphase to a large power.

**Separated.** At the midpoint use the [end-corrected sign sum](../calibration/INVARIANT.md) Q with the odd bonds active. It commutes with AB and

    (2−√2)H ≤ Q ≤ (2+√2)H.

For the staggered control ⟨Q⟩<.065 gives the upper bound immediately. For the original separated packets the two invariant tests below yield

    ‖(A†−B)y‖ = ‖(I−AB)y‖ ≤ ε=.051,       ‖(Q−8I)y‖ ≤ η=.25.

Here the norm equality follows by multiplying by A. Let p_A and p_B be the respective probabilities of exactly one odd answer in each layer on y. Since the only possible multipliers are 1, −i and −1, the imaginary part of ⟨A†−B⟩ equals p_A+p_B ≤ ε.

Put z_A=(I+A†)y/2 and z_B=(I+B)y/2. Their difference has norm at most ε/2. For either layer L let H_L sum its I−Sⱼ. In the simultaneous sign basis,

    Re⟨z_L,y⟩ = ‖z_L‖²,   ⟨y,H_L y⟩ = 4(1−‖z_L‖²),
    ‖√H_L z_L‖² = p_L.

Since ‖√H_L‖≤2, either z has ‖√H z‖≤√ε+ε by the triangle inequality on the two layers. Consequently

    8‖z‖² ≤ |⟨z,Qy⟩|+η ≤ √[(2+√2)(8+η)] (√ε+ε)+η.

The last step uses Cauchy for the positive Q. Sum the two layer prices to get the stated high floor. These inequalities cover every normalized input passing the invariant tests.

## How to check the separated premises

* The minus port comparing identity and one aligned sweep has probability ε_actual²/4. This assumes calibrated relative phase with the same stock and exterior. A which-arm record would give 1/2.
* Write Q=W(I−R). Here W=299 is the total coefficient of the 99 active signs, 198 neighbouring terms and two ends. R averages the corresponding swaps or swaps conjugated by one turn. Interfere idle with one draw, or with the ordered product of two independent draws, without reading intermediate signs. The plus probabilities give 2p₁−1=⟨R⟩ and 2p₂−1=⟨R²⟩. Thus ⟨Q⟩=2W(1−p₁) and the squared distance from eight is

      (W−8)² − 2W(W−8)(2p₁−1) + W²(2p₂−1).

Absolute errors of 10⁻⁸ per port including calibration preserve the bounds. Separately, a .0001 preparation error in norm fits the bounds at the ideal simulated rates since ‖Q‖<28 and ‖Q−8I‖<20. These are sensitivity checks. The two-draw coherent test costs more than the raw window reader. The calculations assume the registered gates and intact coherence.

The sign reversal shows why this cannot establish an unrestricted breakup threshold at rest. A cheaper separated preparation exists on the same guide. Persistence and a lower measured duration response than a particular released pair can coexist with this alternative. No energy exchange with that channel was tested. The argument does not identify three charged constituents or either nucleon.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_04
.venv/bin/python -B -W error -m "$p.pair_work"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_pair_work"
~~~
