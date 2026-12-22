# Finite source, exchange and readout implications

The statements below concern the same bare signed load exception and the declared native guide apparatus. They establish an operational exchange phase, not an unstated spin or relativistic field identification.

## 1. Native gate identity, including its phase

The full native 99-state law has a reducing blank-memory load subspace `J` and satisfies, exactly,

```
hκ J = J [(I−S)/2 + κ C],
C|n_a,n_b> = (n_a−n_b)² |n_a,n_b>,
S|n_a,n_b> = |n_b,n_a>.
```

The symbolic native-law checks in `native_checks()` verify the reduction and the reference identities. `C` commutes with `S`. Thus the native exponential on this code is

```
U(t) = exp(−iκCt) [P_+ + exp(−it)P_−],
P_± = (I±S)/2.
```

At `κ=8` or `κ=4` and `t=π/2`, every contrast phase `exp(−iκCt)` is one because `C` has integer squared contrasts. Hence

```
U(π/2) = (I+S)/2 − i(I−S)/2,
U(π) = S,
U(3π/2) = U(π/2)*.
```

These identities hold on all nine load words. The code checks them symbolically, not just on an assigned two-state subspace. For one unequal endpoint pair the half pulse is `[[1−i,1+i],[1+i,1−i]]/2`. Equal endpoints have zero native seam generator and remain unchanged. This fixes the full gate phase relative to an idle load configuration.

Consequently the native π-pulse subgroup acts by an honest permutation of load words, rather than an arbitrarily selected projective lift. Composition cannot create a minus sign on a sharp load word restored by a permutation. This statement is restricted to that actual pulse subgroup; continuous exposures and private-reference phases can produce other measured phases.

## 2. A collision-free exchange on the same guide

The two sources occupy guide ports `a=14` and `z=24`. The receipt supplies fifteen adjacent native seams in each direction around the actual fifteen-port ring. Track two origin labels solely to audit the routing. Each activated seam has exactly one occupied end on this branch, no step collides the sources, and the final origins are reversed. All stores remain untouched.

This is a closed path in the space of unordered two-exception configurations. Its native operator restores the word `{a,z}` with positive amplitude, by the gate identity above. The two-store word `{b,c}`, with `b=22,c=34`, is unchanged at every step because all pulsed endpoints there have equal background loads. These are not hidden identity labels in the measurement: the measured outcome is the unordered pair after recombination.

The entire fixed-two-exception sector on the nineteen enrolled physical ports is propagated. Its dimension is `choose(19,2)=171`. This is the reducing sector of the native site-load law, not a symmetrization postulate supplied to the source. Remote compensating exceptions are identical on all branches and have every coupling parked during the experiment.

## 3. A native phase standard

The model already supplies the load-zero private reference at degree-five sites. The full reference reduction gives `κ n²` while keeping the reference at zero. Route the storage branch to its existing degree-five neighbor and back using the same native π gates. Relative to unit filling the intervening phase is

```
φ_s(τ) = exp[−i δ_s τ],
δ_s = κ((1+s)²−1),
s ∈ {−1,+1}.
```

The common phase `exp(−iκτ)` multiplies every branch and drops out of all recorded probabilities. Positive exposures `τ=jπ/(2|δ_s|)`, for `j=0,1,2,3`, give the required four relative phases. These quotients are checked symbolically against the native reference energy, including the opposite signs of `δ_s` for vacancy and excess. The known negative phase is a physical apparatus control, not a postulated statistics sign.

For each guide/store pair the independent one-exception calibration splits a sharp exception, applies the full exchange route plus the direct return seam, and recombines. It reads positive interference. A known reference half turn reads negative interference. Both use the same load meter and original physical stores as the mass experiment.

## 4. Original-start exchange observable

After the two source half pulses, amplitudes on `{a,z}`, `{a,c}`, `{b,z}`, `{b,c}` are respectively

```
−i/2, 1/2, 1/2, i/2.
```

The collision-free exchange returns the first and last configurations to themselves. It maps the middle two to `{z,c}` and `{a,b}`, which occupy a whole guide/store pair. Those branches are retained as separate outcomes. They are not postselected away.

Let `θ` be the exchange phase of the guide branch relative to the stored branch after independent path calibration, and let `φ` be the known reference phase. Native inverse half pulses give the original-start score

```
S(φ) = P({a,z}) + P({b,c})
       − P({a,c}) − P({b,z})
     = (1/2) cos(θ−φ).
```

The same-pair outcomes and every other pair have score zero. With four reference phases,

```
Re exp(iθ) = S(0)−S(π),
Im exp(iθ) = −sign(δ_s) [S(phase-index1)−S(phase-index3)].
```

The nominal native word has `θ=0`. At zero reference phase the two bright outcomes and two same-pair outcomes each have probability one quarter. At reference phase π the bright weight moves to the two dark outcomes. At either quarter phase the four coincidence outcomes each have probability one eighth and the same-pair outcomes each remain one quarter. The exact propagation computes these probabilities from Gaussian integers with a common denominator; no floating exponential or manually assigned exchange matrix enters them.

## 5. Clock and count errors

Each seam appointment is a positive number of quarter pulses. The inverse half pulse is three positive quarter appointments, not a negative-time oracle. An independent isolated native dimer on the existing timer seam `(1,5)` records crossed/not-crossed outcomes with probability `sin²(t/2)`. Every timer exposure lies on its short branch `[0,π]`, so an interval on that probability gives an elapsed-time interval by `2 asin(sqrt(p))`.

Seven timer settings have `2^32` starts each. A union-bounded Hoeffding probability radius `sqrt(log(2·7/0.005)/(2·2^32))` allocates total risk 0.005, with an additional numerical conversion allowance. It requires no numerical tail-quantile evaluation. The repeated-pulse hypothesis is stated explicitly: each appointment remains inside the corresponding independently calibrated window. This executable model has the nominal controlled exposures; physical drift outside those windows would need its own measurement.

For a seam pulse, the native operator norm on the admitted equal/unequal load sector is at most nine. If each quarter appointment has error at most `ε`, a word of `m` quarter appointments differs in state norm by at most `9mε`, using the unitary Duhamel bound and telescoping products. The private-reference phase, after removing its common scalar, adds at most `|δ_s| ε_phase`. A score in `[-1,1]` changes by at most twice that state-norm bound. These are conservative worst-case coherent errors; no independence of individual pulse errors is assumed.

Each of the forty-eight detector panels has `2^26` original starts. A union-bounded Hoeffding radius for a score of width two allocates the remaining risk 0.005:

```
ε_count = 2 sqrt(log(2·48/0.005)/(2·2^26)).
```

The detector and clock union therefore gives confidence at least 99% under the stated calibration hypothesis. The two score allowances are summed in each phase quadrature. No original-start outcome is discarded or renormalized by a heralding probability.

## 6. Mass attachment and spin scope

The free one-exception guide restriction is rebuilt from the original native Hamiltonian, not transferred from a separate field model. Its native source word prepares the existing uniform mass-reference mode. The exact ring Laplacian has rank fourteen, so that resting eigenspace is one-dimensional. The cyclic address action is an ordinary permutation with `T^15=I`.

These facts attach the exchange result to the identified native rest/recoil material. They do not turn a guide address cycle into a physical three-dimensional `2π` rotation, establish three-dimensional statistics, or assign a Standard-Model particle name. A different spin action, dressing or many-body defect needs its own physical preparation and observer readout. No arbitrary representation lift on this positional sector supplies that missing identification.
