# Does the sign change survive at the full price?

**Yes in the three shortest geometries.** At the same electric
price the product P of resting work and excess curvature is
below 2/3 with only depth active and above 2/3 with one
or both lateral directions active.

[Reserved comparisons](SHAPE_PLAN.md) · [Position solve](binary.py) ·
[Independent derivative](WEAK.md)

| Shape | Rest work | Neutral curvature | Charged curvature | P | (P−2/3)/κ |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 × 1 × 2 | .007292 | −182.8571 | −91.8368 | .663690 | −.035722 |
| 2 × 1 × 2 | .014497 | −95.0509 | −48.1902 | .679319 | .151823 |
| 2 × 2 × 2 | .018099 | −79.8440 | −41.8245 | .688113 | .257356 |

The [position calculation](binary.py) uses 192-bit balls
at κ = 1/12 and at one sixteenth and one thirty-second
of that price. The predicted coefficients at zero price
are −.035722, .152206 and .258409 respectively. At one
thirty-second the measured quotients are −.035722,
.152194 and .258376. They have the reserved signs.

## Why a small solve includes every response channel

Keep the [periodic law](../PLANE.md). With periods one
or two, every undriven sine vanishes. The two opposite
paths between repeated neighbours carry their own phases.
The zero-drive one-body operator is β times the positive
semidefinite convolution w with symbol r+c(1−cos z).
The charge kernel G below is in position space, with
its uniform component removed. Let U = κG(0).

Filling both negative rail slots at every cell gives
zero excess at every owner and minimizes the free energy.
A uniform positive addition costs U exactly. Every
position of that single excess has the same field cost
and its uniform orbital has zero kinetic energy. The
same argument applies to a negative withdrawal.

For completeness exclude a cheaper state. Above the free
zero shell the free gap is at least 4/3. In the shell
the [compression](../PLANE.md) has neutral energies
0, 2U, 4U and charged energies U, 3U since all nonzero
modes have b₄ = 1. The field has norm at most
v = 4Nκ × 3/8 by its Fourier values and the occupancy
cap. Put s = 3U/2 and d = 4/3−s. The code checks d > v.
Write a vector as x in the zero shell and y outside.
Completing the square gives

    ‖√V(x+y)‖² + d‖y‖² ≥ d/(d+v) ‖√V x‖².

Indeed ‖√V x‖ ≤ ‖√V(x+y)‖ + √v ‖y‖ and apply Cauchy.
On the charged space orthogonal to the two uniform
additions the compression costs 3U. The displayed
inequality bounds the energy there above s. On the
neutral space only the filled reference can have zero
energy by positivity. This identifies the ground
branches for the response formula.

## Account for the intermediate pairs

In position space write e for one depth step. The first
phase derivative exchanges the two rails at offset e
with coefficient ±c according to spin. The second derivative
has zero expectation on the filled reference and adds c
on the uniform positive orbital. At zero drive the number
on each rail and in each spin slot is conserved. The
inverse in [the response equation](DRIVE.md) can therefore
be taken exactly in the sectors reached by one derivative.
Other sectors have zero matrix element.

For the neutral sample put the hole at the origin of
relative coordinates. At total momentum zero its motion
contributes the same convolution as the positive
occupation. The relative operator on separation r is

    A = 2w + diag[2κ(G(0)−G(r))].

The source for either spin is ±c√N times the vector at e.
Thus E₀″ = −4c²N (A⁻¹)ₑₑ.

For the positive sample let r,s be the two occupied
positions relative to the hole. The relative operator B
contains w on each index and w acting by simultaneous
translation on both. The latter accounts for hole motion.
Subtracting the resting U leaves the diagonal

    2κ[G(0)+G(r−s)−G(r)−G(s)].

Write D(r,s) = 1 when s = e and zero otherwise. The
opposite-spin source is cD up to sign. Equal spins give
c(D−Dᵀ)/√2 from the normalized antisymmetric embedding.
The response is therefore

    E₊″ = c − 2c² [⟨D,B⁻¹D⟩ + ⟨D−Dᵀ,B⁻¹(D−Dᵀ)⟩/2].

The two inverses have at most 8 and 64 rows. This
reduction uses the special periods. It establishes a
drive response with lateral motion enabled. It cannot
test propagation over large distances.
