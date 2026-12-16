# A nonlinear comparison survives angular refinement

**Two source bits can change the amplitude of a pilot without moving its front.** Near one appointment they reverse its sign. Locking two direction choices together can even produce an apparent response at spacelike separation. The same local pulse and exchange law underlie all three results.

[Results](mark_product.json) · [Calculation](mark_product.py) · [Independent checks](test_mark_product.py) · [Linear probe bound](mark_tail.md) · [Front criterion](../row_27/field_front.md)

## 2a · C controls a pilot

Use the wide [signed compact release](mark_limit.md), width 1/80, on K independent E,D guide pairs with load t/K each and a **shared** hidden fair sign. Keep equal charges for colours 1 and 2, zero internal flux and the same compensating exterior. At N=960 C collects signs from E1542…1545 and D1542…1545, counting two continuing writes per sweep. The conversion m=1/8+n/N, registration, fresh preparations, phase references and classical control are supplied. Lengthen guides at higher resolution to cover the stops. These are simulated follow-ups.

1. At C's mark a read the binary tap answer U on one pair chosen uniformly. On a *different* pair drawn without replacement read V at a projected stop for B. B's setting has label b=a+R+d/N and displacement R=1/8. Use d=0,1,2. For T=2NR choose rings j=0…T with weights 1/T and half weight at both ends. Ring j uses label a+(d+j)/N. With K a multiple of 2T these are equal-weight directions after replication. C's tap is independent of direction.
2. Send U to the operator of an independent blank guide pair. Prepare the [angular pilot](../row_27/angular_pulse.md) with the E profile amplitude multiplied by U and the D profile unchanged, relative to their blanks. Take the terminal quadrature products XᴱYᴰ and YᴱXᴰ in separate settings after d+j′ sweeps. Draw j′ **independently** with the same weights. Multiply each answer by V and sum the means. No attempt is discarded. The separate pilot can run after receiving U. Its measured wait starts at its own preparation.
3. Repeat without using U or V to measure the bare pilot L. Use fresh source copies to measure the blank probability c of one guide pair. Varying the control phase, counting colour and holding independent copies are apparatus operations.

Write hᵢ=N(gᵢ₊₁−gᵢ₋₁)/2 for the measured profile in the [sign calibration](signed_marks.py), and a bar for the ring mean. The conditional mean of each source bit is the hidden sign times c√(πt/(2K)) hᵢ/N. The bare pilot at a single lag has mean Im W, equal to −1/2 at lag one and zero at every other nonnegative lag within the tested horizon. Consequently

    L = meanⱼ Im W(d+j),
    raw contrast = E[UV] L = πt c² h(a) meanⱼ h(b−R+j/N) L / (2KN²).

Use the same two field normalizations as in [the shared-colour test](mark_tail.md). Multiply the raw contrast by 4N²ab for the pilot and 2KN²ab/π for the two source signs. Its zero-load derivative is

    (4N²ab L) × [a h(a)] [b meanⱼ h(b−R+j/N)].

This is the response of a **product** of two signed readings, with one supplied independent pilot. The expression uses the distinct-channel part of the source comparison, so it does not require simultaneous quantum measurements at two times on a single path. At unit load divide the scaled contrast by c² to obtain the derivative on this family. Check the bracket product separately by the two source bits even when L=0.

| N=960, K=480 | Raw contrast at d=0 | Bracket product | Raw at d=0 with j′=j |
|---|---:|---:|---:|
| C sweep 354 | +7.8294 × 10⁻¹¹ | −3.23532 | −5.5797 × 10⁻⁹ |
| 360 | 0 | 0 | 0 |
| 366 | −7.8294 × 10⁻¹¹ | +3.38424 | −5.7119 × 10⁻⁹ |

The equal and opposite held result follows from odd h around sweep 360. Reflection flips the first factor and preserves the trapezoidal tail sum because the far endpoint lies beyond the support. Randomizing the sign separately on each pair kills the product with unchanged individual powers. Absolute error below 3.9 × 10⁻¹¹ per assembled raw contrast separates either independent result from the zero control. No such count precision is claimed.

## 2b · What did the ordering change?

For d=0,1,2 the exact L values are −1/(2T), −1/(4T), 0. Thus the extra response also vanishes at two extra sweeps despite nonzero source products at 354 and 366. The bracket product is unchanged by increasing K eightfold. It converges for the smooth pulse to

    a h(a) · b [g(b+R)−g(b−R)]/(2R).

This finite modulation survives any compatible angular refinement, including K growing faster than N². Its raw contrast at the aligned front costs order 1/(KN³). The bare sampled field kernel grows like N at the front. Its continuum interpretation requires smooth windows. Multiplication by the smooth source envelope preserves the support of the front and can attenuate or erase it. It cannot generate the derivative of a delta function required by a moving front.

**Control outside the front.** Separately assemble the ordered comparison at b−a=R/2. Some projected orders reverse. For a negative lag use a separate positive wait and negate the imaginary reading. This is a comparison of records, without a signal sent backwards. The two unit lags now have equal weight and cancel exactly for independent rings. Locking j′=j leaves every single setting frequency intact but replaces the product of averages by an average of products on the same ring. The scaled derivative is then

    −2(ab)² h(a) [N(h(a+1/N)−h(a−1/N))/2] / R.

Only the two unit lags enter. At sweep 354 it gives +10,360.92 instead of zero, with the same gains. The locked expression has a generically nonzero smooth limit. Such a response fails the spacelike locality test for the proposed labels. The programmed ring delays and the separate U-controlled launch do not establish signal propagation between the assigned locations. Neither control supplies a physical change of geometry.

Run `.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.mark_product` and the adjacent pytest module from the repository root.
