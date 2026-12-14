# Can 290 and 291 compare a returning phase despite the timing ambiguity?

**Yes, in the colour protocol.** Exchange the roles of sender and relay. Mark the relay in half the settings. The two senders can now compare the phases carried across the middle visit even when the unmarked return vanishes. A phase applied at 291 gives the opposite sign from the same phase at 290. The ordinary release gives zero difference, including on the two preparations whose [first answers](first_answer.md) differ by .13642 counts.

[Protocol](relay_phase.py) · [Rates](relay_phase.json) · [Checks](test_relay_phase.py) · [Earlier single waiting port](wait_loops.md)

## 2a · Three counts on the same five holders

Reuse the [Level 4 release](../row_26/shared_relays.md) on 291–290–481–483–480, numbered 0 to 4. The receipt pins the chart, manifest and source comparison. Use the same six stationary preparations, common exterior and A origin. A serves 01 and 23. B serves 12 and 34. Count continuing records including waits. These are simulations on fresh copies. Supply the aligned colour frames, launch and readout addressing, replacements and local phase pulses between counts. All four contacts stay live.

* At release the sender replaces its colour by the plus or minus superposition of two agreed colours, (|0⟩ ± |1⟩)/√2 in local frame notation. Run A.
* On the partner, called the relay, apply either no mark or a phase π on |1⟩. Write m = +1 or −1 respectively. Run B. The relay at 291 waits. The relay at 290 encounters 481.
* Just before the next A, erase the sender's colour and replace it by the uniform mixture. Run A. At count three that sender tests the plus ray or (|0⟩ + i|1⟩)/√2. Keep every outcome. Subtract the minus launch hit rate from the plus launch hit rate. Use the two differences as real and imaginary parts of Cₘ. No read or reply decision occurs at the relay.

The reset removes the returning detector's own memory. At the last A it can receive the earlier signal only through the relay. Without this reset one must separately account for a local contribution. No pulse is timed by the recognition of another.

Average each rate over 216 common frame choices. In coordinates of the instrument apply independent cube-root phases on colours 1 and 2, a permutation of the three colours, then one of four basis matrices, all choices uniform. The matrices are identity and Uⱼ with entries exp[2πi(jr²+rs)/3]/√3 for j = 0,1,2. This is equivalent to rotating the instruments in the opposite order since all the [ordinary contacts](../../SPEC.md#the-local-comparison) commute with common rotations. The π sign can be made by six π/6 turns in the selected frame. Single-address pulses, the extra frames and the ability to fit the controls between visits are apparatus assumptions.

## Separate phase from gain

Let α and β be extra phases on |1⟩ at the relay immediately before and after B. They are zero on ordinary runs. Define G = (C₊ − C₋)/2. The prior [local sign comparison](../row_26/contact_tensor.md) gives p, the odd probability on 12 after just the 23 turn on the untagged preparation. The [two stationary repeats](../row_26/stationary_pair.md) predict p = (o+i)/2. This predicts the new data without any return calibration.

    Relay 291     Cₘ = m exp[i(α+β)]/4
    Relay 290     Cₘ = exp(iβ) [1−3p + (5−3p)m exp(iα)]/32

Thus the phases of G differ by exactly the two relay phase sums subtracted in order 291 minus 290, modulo whole turns. Both gains are positive, 1/4 and (5−3p)/32 ≥ 1/16, even on nonstationary launches. Only the substitution of the two repeat rates requires stationarity.

| Source | p | Bare C₊ via 290 | Bare C₋ via 290 | Gain via 290 |
|---|---:|---:|---:|---:|
| Reference or uniform | 1/3 | .125 | −.125 | .125 |
| Random odd pair | .4 | .1125 | −.125 | .11875 |
| Y, ψ or conjugate ψ | .5 | .09375 | −.125 | .109375 |
| Antisymmetric triple control | 1 | 0 | −.125 | .0625 |

For the last row take the antisymmetric colour triple on 290,481,483 with both ends uniform and independent. With no mark this comparison misses the entire echo. A +π/6 turn before B on 291 alone gives +π/6 in the comparison, while on 290 alone it gives −π/6. A +π/6 turn before and −π/6 after B on 290 gives zero in the comparison, yet on ψ the imaginary part of the unmarked C₊ is +1/128. Simply reading its phase would give a false shift. An extra local phase on the sender during this interval drops out by the reset and the disjoint B contacts.

### Derivation

On a pair, averaging the initial cube-root phases retains matrix units only between words with identical colour counts. Averaging permutations leaves a combination of identity, swap and the equal-colour projector. The four final bases take the last projector to (I+Swap)/4 by their second moment. Every single marginal becomes uniform. In particular the pair 12 after absorbing the commuting 23 turn has matrix

    R = [(3−s)I + (3s−1)S]/24,    s = 1−2p,    S = Swap₁₂.

The remaining initial sender correlations were discarded by the launch. Contact 34 during B and 23 during the last A cannot change the local reading. For relay 291, each 01 encounter halves the input difference against a uniform partner. B leaves that holder alone.

For relay 290 propagate the input matrix unit D = |1⟩⟨0|. The other term of the launch difference is its adjoint. The first 01 encounter, tracing out the sender, gives on 12

    (D⊗I/3 + i c [D⊗I,S])/2,      c = (3s−1)/24.

Put z = m exp(iα), V = diag(1,z,1). Rotate 290 by V before the B turn. The product term gives zD/4 on 290 after B. The rotated commutator is [(VD⊗V†)−(V⊗DV†)]S. Using tr₂[(A⊗B)S] = AB yields another 3c(1+z)D/4 from its contribution. Rotate by β and halve at the final contact with the uniform replacement. The two terminal projectors read the real and imaginary parts of the resulting coefficient. This proves the expressions above.

## 2b · What carries to the clock question?

At fixed outer odd rate, the [two equal shell means](equal_shells.md) give M = 48 δi = −1024 δ|G via 290|. The **gain** independently recovers M = 16 toward ψ and M = 9.6 for Y minus random odd. Those conditional geometric predictions give a **positive** log-spacing slope κM/2. The measured phase difference stays zero throughout both mixtures. A common fixed nonzero conversion from that phase difference alone to the predicted change of log spacing therefore fails.

With total absolute error ε per hit rate, each G has error at most 2√2 ε. At ε = .0000010001 including rounding, the phase difference has angular error below .000057 radian using the two minimum gains and the sum of the two arcsine bounds. The error is below .000038 on the stationary table. Two measured gains contribute less than .0058 to the M comparison if the outer matching is exact.

To read an actual clock difference from these phases would require a common calibrated proper frequency, stable launch and detector phases, and transport of that phase through the contacts as modelled. Common additive phase on the two complex returns cancels. Independent drift at the two instruments would survive. A detuning acting *during* exchange with 481 need not reduce to rotations on either side of B. The release supplies no such independent frequency. The preparations are disturbed by the send and reset. No proper interval, light path or bearing is inferred from these colour records.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.relay_phase"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_relay_phase"
~~~
