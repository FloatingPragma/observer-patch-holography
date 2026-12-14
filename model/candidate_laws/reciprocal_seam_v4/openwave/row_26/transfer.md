# Can a neutral group move while every face reads zero at both ends?

**Yes, on six connected holders.** On the successful transfers the three positive signals arrive together with the negative one. Their colour order is transmitted coherently. At both ends the observers on every face sum their directed electric readings to zero. Halfway through the transfer, a signed face reading changes the arrival probability by a factor of two. Recording the magnitude alone leaves it unchanged.

[Contact survey and rates](transfer.json) · [Simulation](transfer.py) · [Independent formulas](test_transfer.py) · [Finite interference identities](TwoRoutes.lean) · [Collider replay](transfer.mjs) · [Two launches with the archived stocks](relay.md) · [One-site colour test](singlet_port.md)

## First experiment on a prepared copy

Use the [Level 4 survey](quiet_stars.md), release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Of 218 strict contacts, 136 have three enrolled links at each end and 19 put the central contact second on both lists. Their archived central stocks differ from the preparation below. Use the first of those 19 in vacancy address order. All results after preparation are simulated.

Call holders **177, 154, 179, 188, 157, 155** seats 0 to 5. In this note the numbers are indices on a guide. In the order 02,14,01,03,15 the contact priorities are 22,31,34,36,35. Each holder counts continuing records, including waits, starting from release. Run 02 and 14 together, then 01, then 03 and 15 together. Repeat once under the [registered rule](../../SPEC.md#the-local-comparison). Supply the synchronized starts, isolated tree, zero exterior and stationary face background. No simultaneous transverse evolution occurs.

Start with L,r,s,t,V,V. L has charge −3 thirds, V is vacant and r,s,t are positive singles of charge +1 third each. The directed electric readings are (−1,0,−1,−1,0) on the five links. The first arrival is at count 6, defined by a lower at 1, positives at 0,4,5 and both seats 2 and 3 vacant. The final field on those trials is (0,−1,1,0,−1). Both fields are gradients of the potential −1 at the occupied centre and zero elsewhere. The entire electric square is three in both cases. The two occupied outer links change and the common link reverses.

These are the only two minimum-electric layouts. The incident readings at the lower add to −3. With degree at most three their squared sum is at least three, with equality only for three readings of −1 and every other link zero. At this junction the two layouts are also the only ones with zero circulation. On **both** [quiet examples](relay.md) the four face equations reduce in field order to (x,y,x−y,x,y). The charges must be (3x−y,3y−x,−x,−x,−y,−y). The single lower cannot occupy a repeated position, so exactly one of x,y is −1 and the other zero. This last criterion depends on the measured faces. For example the three-face contact 2492–2486 admits (−1,0,−1,3,0) with zero circulation and electric square 12.

## Two amplitudes and a calibrated intervention

At count 3, sum the electric readings around face 62 of the [enrolled chart](../../../reciprocal_seam/openwave/row_29/forced_step/forced_step.py), retaining its orientation. Only the combination K = −E₀₂ + E₀₁ + E₁₅ contributes. Compare the following settings. Each denominator includes every launch.

| Setting at count 3 | Arrival at 6 |
|---|---:|
| No earlier reading | .00390333728 |
| Record K and keep both signs | .00195166864 |
| Record only the magnitude of K | .00390333728 |
| Record only the sum of the five squares | .00390333728 |
| Apply exp(iπ K/12) without a record | 0 |

Copying just the magnitude preserves all alternatives with the same answer. Copying every field then discarding the signs implements another instrument. The readout and phase are supplied controls.

Starting at one end and working back from the other leaves exactly two contributing histories of interchanges. No successful history encounters two positive singles on an active link. Both deliver the same ordered triple t,r,s on 0,4,5. The following entries refer to the two terms in the amplitude. On an unmeasured launch neither list is an observed trajectory.

| Quantity | First alternative | Second alternative |
|---|---|---|
| Interchanges, one bit per edge in visit order over two sweeps | 0110110111 | 1110110110 |
| Electric squares after counts 1 through 5 | 4, 7, 16, 15, 12 | 12, 15, 16, 7, 4 |
| Field at count 3 | −1,−1,2,−1,3 | 3,−1,−2,−1,−1 |
| Four face sums at count 3, faces 62,74,75,83 | 6,−2,−4,0 | −6,2,0,4 |

Here is the action calculation. Write χ = 1/108, g = π/4, d = (E²−E′²)/2 for the initial and exchanged readings on a contact. After its common phase exp[−i(g+χ(E²+E′²)/2)], the stay and exchange factors are

    w = hypot(g,χ d)
    S(d) = cos w − iχ d sin(w)/w
    X(d) = ig sin(w)/w.

Include χ times each idle electric square once per count. Multiplication along either history gives the same amplitude

    A = exp[−i(10g+60χ)] S(−4) S(1/2)² X(1/2)³ X(3/2)² X(9/2) X(4).

The two products agree by reversing the order of the contact factors and reflecting the tree. A pulse exp(iθK) therefore gives arrival probability 4|A|² cos²(6θ). A record with orthogonal pointers adds the two probabilities instead. This derivation holds for every colour triple including repeated labels, arbitrary superpositions and an external reference. Conditional on arrival, the map on the three labels is precisely a cyclic permutation. A [single local reading on separate copies](singlet_port.md) tests the singlet content of the input. Arrival alone has no such selectivity.

## Limits for an energy or gravity reading

A detector restricted to face circulation at the two endpoints misses the change of position altogether. Even a detector of the middle electric square misses the difference between the alternatives. Position, electric cost, intermediate signed circulation and the effect of recording it are four distinct readings. The electric part alone can increase during motion and the active price changes at switches. The arrival comparison establishes one step with a known success rate. It supplies no persistent bound state, mechanical breakup cost, measured radiation, absolute mass or area response.

Run from the repository root. The independent replay uses the Collider’s settlement and compiled local exchange columns. It enumerates all contact alternatives on the six holders. The three-holder browser player does not perform this experiment.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.transfer"
.venv/bin/python -B -m "$p.relay"
.venv/bin/python -B -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_transfer" "$p.test_singlet_port"
node model/candidate_laws/reciprocal_seam_v4/openwave/row_26/transfer.mjs ../large-defect-collider
~~~
