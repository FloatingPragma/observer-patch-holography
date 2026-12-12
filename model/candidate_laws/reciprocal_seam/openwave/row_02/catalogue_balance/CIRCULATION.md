# Can a trapped charge be weighed without assuming free flight?

**The two opposite pushes both give energy back on the second preparation.** A weak impulse can weigh a particle in a trap when the impulse translates its mechanical momentum and leaves its binding and support energies unchanged. This test uses the same three owners and the same wait times for both preparations. It retains every launch line.

[Calculation](circulation.py) · [Readings](circulation.json) · [Independent energy line sum](test_circulation.py) · [Three-position instrument](IMPULSE.md)

On the radius-7,904 lead 79044661257994, take the enrolled hexagon in order 1553752664, 1553752667, 1553752665, 1553752998, 1553752999, 1553752996. The first three owners are A, B and C. Use the release `20261203-electric-seams-v1` with Level 202 manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The mounted records identify all six contacts. The following are calculated measurements on copies.

Number the edges 0 through 5 from A→B. Start with A holding the negative single and B and C empty. Make full exchanges on edges 1, 2, 3, 4, 5, 4, 3, 2, 1, 0 in that order. This swaps the two ends the long way and then the short way. Every owner gets its stock back. Each outward electric reading around the rim changes by −3 thirds. The other three stocks may be arbitrary. Retracing restores the opening. This is a booked preparation with the field step parked. Its cost is included in the opening of that trial.

On both openings allow the same two guide contacts, leaving the free field step parked. A movement by one edge changes the field cost by $((F+3)^2-F^2)/36$, where F is the opening in thirds. For F = 0 this is ¼ per hop, for F = −3 it is −¼. The two generators differ only by reflection and a constant. Use identical three binary waiting choices on each opening. Compare odd-exchange probabilities on both contacts and local occupancy before and after the smallest signed [pulse](impulse.py). No occupancy changes during the pulse. The stationary ensembles can store different amounts of extractable work.

| Rim opening | Work at +π/6 | Work at −π/6 | Curvature at zero |
|---|---:|---:|---:|
| 0 | +0.043218 | +0.043218 | 10/31 |
| −3 | −0.008644 | −0.008644 | −2/31 |

For every phase q in the guide’s pulse family the work is $C(1-\cos q)$. An independent calculation gives $C=2\sum_{jk}p_j(E_k-E_j)|X_{kj}|^2$ from all three energy lines and their position transition strengths. Here $p_j$ is the stationary population launched at A and X counts positions. In the second setting the downward contributions dominate. The two exact coefficients measure the susceptibility of the prepared charge on this guide.

For any convex mechanical kinetic energy T and equal opposite momentum increments d, the sum $T(p+d)+T(p-d)-2T(p)$ is nonnegative for every initial momentum p. Averaging preserves that bound. This covers a nonrelativistic positive mass and a free positive relativistic dispersion inside a position-dependent trap. The second preparation violates the bound, even for arbitrarily small nonzero q on the stated interpolation. This excludes interpreting these pulses and work readings as such a measurement on both preparations. The negative sign does not assign a negative mass to the charged single.

## Could the lowest line do better?

Grant an ideal detector that selects the lowest guide energy. The negative response disappears. On the original and reflected guides the curvature is 0.573627 for both. Reversing the ten exchanges from the blank opening gives F = +3. This third setting gives 0.370058. The acceptance probabilities of the supplied filter from A are 0.634775, 0.098240 and 0.860591, respectively. The separate [eigenvector check](test_circulation.py) brackets the lowest root with rational endpoints. The guide response changes even after removing the downward transitions.

These results do not forbid a trap changing a bound system’s response. They show why a positive value alone cannot be used here as an apparatus-independent inverse mass. A calculation converting this particular response to a rest energy would have to include the guide and its field.

From the research checkout with the release mounted run

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.catalogue_balance.circulation ../large-defect-collider --verify
```

## Use a measured energy increment to eliminate the donor

At zero opening, grant that the first two stationary lines are internal levels of the same body. Grant that each of them has a free translational response. Then the lower rest energy R can be inferred without knowing the donor energy or the absolute momentum per pulse. This is the [known-increment calibration](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RecordMass.lean) applied to inverse response, with one common speed scale as a hypothesis.

Write K for work and v for signed speed. On a sharp massive branch $v^2/K$ tends to $2c^2/R$ at zero push. The two measured guide functions $K=C(1-\cos q)$ and $v=C\sin q$ make that limit $2C$. On the second line the same relation must hold with $R+\Delta$ in place of R. From the two odd counters, the middle occupancy and the separation of the two lines,

$$
C_0=0.57362656,\qquad C_1=0.08776809,\qquad \Delta=0.62756719.
$$

Both coefficients are positive. The implied rest energy is $R=\Delta C_1/(C_0-C_1)=0.11336712$ and the implied speed limit is $\sqrt{R C_0}=0.255011$ links per exposure. The separate quarter-turn counters on the lowest line at the first positive or negative pulse give a speed magnitude of **0.286813**, above that limit. Even the two lowest lines fail this interpretation. The third line has negative curvature. This rules out using those orbital levels as internal mass increments on this guide. It makes no assumption that all trapped orbitals must behave as free bodies.

[Detector calculation and passing calibration controls](test_circulation.py)
