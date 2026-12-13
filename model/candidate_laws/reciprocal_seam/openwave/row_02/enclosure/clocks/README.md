# Can two outside clocks weigh the known increment?

**Both clocks receive one another's signals. Neither changes when the stationary field gains 1/9.** A third clock using one of the suppliers does shift. Its own exchange has changed.

[Predicted exit fractions](readings.json) · [Calculation](read.py) · [Independent ordered-product check](test_read.py) · [Earlier two-clock experiment](../../../row_27/catalogue_link/geometry/survey/late/NOTE.md)

Use the [eight crossings with the lower at 664](../README.md) on fresh copies before and after the switch. Add 1553752000 to each address. On the seven-face apparatus, 645→690 exchanges a lower and a vacancy, writing +3 electric thirds. The other clock at 646→969 has the reverse order and writes −3. None of their four owners participates in the switch.

On one copy split the reading pair with (I − iX)/√2 for its full exchange X including the electric translation. After n free comparisons recombine with (I + iXχ)/√2, giving the forward exchange phase χ and the reverse phase −χ. Read the exchanged fraction p at χ = 0 or π/2 on separate copies. Keep both exits. The complex contrast is (1 − 2p₀) + i(1 − 2pπ/2). Copying the order erases it. On pilot copies, immediately **before** the split exchange the other pair in full once. Leave it exchanged. Hold the field during bookings. Switch the two roles and repeat. Counts use the supplied paired records and [field calibration](../../../../SPEC.md#declared-construction).

| Receiver | One-count phase without pilot | Added pilot phase at counts 1, 2, 3 |
|---|---:|---|
| 645→690 | 1/240 | 0, 0, 1/486 |
| 646→969 | −7/144 | 0, 0, 1/486 |

Both rows repeat after the switch, including every individual exit fraction. In particular the reciprocal gain ratio is one. This supplies no nonzero gain for the [mass inverse](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RecordMass.lean#L56).

**Two controls.** Omit 688–691 and give the field one free comparison before starting the one-count clock at 645→690. Its electric reading changes by −1/9 and the phase by +1/162. With the complete switch, a separate one-count clock at 645→647 shifts by **+83/2160**, from −23/540 to −1/240. Its neighbour at 647 gave up a colour, changing the clock write d from +4 to +3. Inverting the one-count phase −(2dE + d²)/108 gives **−57/40** on both preparations.

## Checking the signs

For face matrix C set K = CCᵀ. A unit electric write propagates with T₀ = I, T₁ = I − K/9 and T₂ = (2I − K/9)T₁ − I. The two off-diagonal readings are reciprocal, with values 0, 0, 1/81. Each factor of the [ordered clock product](../../../row_28/record_ball/capacitor/tick/README.md) acquires the extra phase −dᵢdⱼ(Tₖ)ᵢⱼ/54. Summing k from 0 to n − 1 gives the positive third rotation.

With no pilot the phase is −[2ndE + d²(Rₙ)ᵢᵢ]/108, where R obeys the same recurrence starting at R₀ = 0, R₁ = I. In a mode λ the factor is sin(nθ)/sin θ, with cos θ = 1 − λ/18, and equals n at zero. The c5 mode overlap gives visibility above 0.964 at all tested waits. The independent check uses the electric and magnetic commutators, the covariance and both exit amplitudes. With 2²⁹ independent trials per setting, a Hoeffding bound over 56 banks gives simultaneous 99% phase-difference error below 0.00055 radians. This is a resolution forecast.

The contacts come from release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. All clock comparisons are simulated. Run from RER, omitting the Collider path to use frozen records alone.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.clocks
python3 -B -W error -m "$m.read" ../large-defect-collider
python3 -B -W error -m pytest -q -p no:cacheprovider --pyargs "$m.test_read"
~~~
