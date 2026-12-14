# Can one signed port exposure reveal the hidden difference?

**At count three, yes, if 291 can be addressed alone.** The [quarter-turn experiment](hidden_signal.md) predicts opposite changes of 0.00018525 at 481 and 483 with the signed π/6 setting. Changing just the colour analyser to an unbiased ray removes both signals.

[Forward calculation](port_pulse.py) · [Rates and contact costs](port_pulse.json) · [Checks](test_port_pulse.py)

## 2a · A held setting and its controls

Use the same [Level 4 bridges and exterior](../row_26/shared_relays.md) on 291–290–481–483–480 and the same [three prepared ensembles](../row_26/history_control.md). These are simulations on release `20261203-electric-seams-v1`, seed 2026120113, Level 4 manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Each holder counts continuing records from the aligned release. Use a fresh trial for each setting and stop. Keep all outcomes.

The [retained booking](../../SPEC.md#what-stays-fixed) gives the [signed setting](../../../reciprocal_seam/SPEC.md#material-repair-and-booked-measurements). On colours its action is exp(±iθP), θ = π/6, for a rank-one port P. Write v for the unit vector parallel to (0,1,φ) with φ the golden ratio, u = (1,0,0), p = (u − i v×u)/√2. Then pp† = (I − vvᵀ − i[v×])/2 as in the [native frames](../../../reciprocal_seam/coupled/make_tables.py). Use this P at 291 immediately before release and the **same transported projector** at the receiver. The chart alignment, single-site address preserving the rest of the preparation, terminal analysers and uninterrupted release after injection are supplied. The booking sets one common pulse on its enrolled support. If all five receive it, common rotation invariance gives an exact null.

Check injection separately on (p + q)/√2, q the conjugate of p. Testing (ip + q)/√2 returns 3/4 versus 1/4. This calibrates the sign. Leaving an unread P-versus-complement record at injection would destroy the signed signal.

Let S be the plus-pulse hit rate minus the minus-pulse rate. Compare S on the plus preparation with S on the minus preparation. For every preparation ρ the signed input difference is 2i sin(θ)[P,ρ]. Hence **halve** every signed result at π/2, without fitting any π/6 rates. The replay predicts from the prior exact fractions and independently propagates the complex port through the visits.

| Receiver | Count | S on minus | S on plus | Predicted change |
|---|---:|---:|---:|---:|
| 481 | 2 | −.04767872 | −.04767872 | 0 |
| 481 | 3 | −.01156484 | −.01175009 | −741/4000000 |
| 483 | 3 | −.03611388 | −.03592863 | +741/4000000 |

Absolute error ≤.00004 per hit rate preserves the sign of either count-three change. By invariance under rotations preserving P, every one-holder output is scalar on each of P and its complement. For a rank-one analyser Q multiply S by (3 tr(PQ) − 1)/2. Thus q reverses and halves it. The ray (p + q + v)/√3 returns **1/3 on each arm**, even with correct injection.

## What did the pulse change on the active contacts?

Measure the odd exchange probability on independent trials stopped just before that contact. Multiply its change from idle by π/2 for the [active exchange cost](../../SPEC.md#the-local-comparison) in radians. The common electric term cancels. For either sign the first cost at 291–290 grows by .01151747, then 290–481 by .00575873. At visit three 291–290 gains .00287937 while 481–483 gains .00289318 on minus and .00286556 on plus. These are local changes from idle at the matched visit. Adding them would count repeated exposures.

For an initial adjacent pair with odd weight w the coefficient of exchange in its rotation-invariant density is (1 − 3w)/12. The pulse changes the exchange trace factor from 9 to |2 + exp(iθ)|², so the first cost grows by π(1 − 3w)(1 − cos θ)/12. On every contact the signs have identical cost. Indeed the pulled-back odd test and the preparation are invariant under common rotations, so averaging P in the signed commutator replaces it by I/3 and gives zero.

The receipt scales rates and pre-visit odd probabilities by 10¹⁰. These comparisons separate the local material responses. They leave controller work, proper stress and the optical time delay undetermined.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.port_pulse"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_port_pulse"
~~~
