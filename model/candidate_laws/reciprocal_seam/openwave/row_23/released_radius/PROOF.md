# From the six cut readings to a held spatial prediction

Use the [Level 4 preparation](README.md) from `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The source and two probes are three **logical charge alternatives** with their electric links. This test concerns that joint instrument.

## Common exterior

The [loader](../two_cut/acquire.py) checks the archive and the enrolled 403–400 service. On fresh copies open a double beside a vacancy at that contact and at 288–291 and 483–480. The other sites are neutral uppers apart from the nine compensating colours listed in each bank. Their initial tree current satisfies Gauss. The [acquisition](acquire.py) follows all 64 combinations of terms through actual dressed full exchanges, checking every sharp intermediate. Transposing two endpoints along a path uses the forward swaps followed by the reverse swaps with the last one omitted. Each intermediate stock returns. The two private coin values have identical charge amplitudes. Absorb each strict minus into its basis word. In that basis the three openings have eight equal positive amplitudes.

After staging all alternatives have the same exterior currents. Only the six listed bridges can differ. Each belongs to no face boundary, so every face step acts identically on the exterior in all eight histories. The exterior can evolve during the wait. Terminal inverse permutations restore the relative translations even when the common background has evolved. Unitarity cancels this common factor in the detector probabilities. This reasoning assumes coherent swaps with no retained route information, the specified terminal c1 reader and the c4 local electric factor **including bridges**. The [radiative calibration](../pulse_scale/README.md) alone does not force the bridge convention.

## Radius and independent phase gradient

In sharp comparisons let d count links whose readings differ when the target bit alone changes. The difference has magnitude three on each of d consecutive enrolled cuts for either location of each probe. The two independent draws differ half the time. On this path the half mean squared separation is d²/4, giving R=d/2. This measures distance in registered bonds. The larger distance is a changed preparation of the same opening.

Write e for the six readings at the first three locations and a,b,c for the change when each bit is flipped. Gauss on a tree fixes the current for each inventory. Hence in word i,j,l the field is e + ia + jb + lc. Marking the target removes coherences between different l. At fixed sharp locations the electric square is H = ‖e + ia + jb + lc‖². Each record gives phase −σ H/2 with σ=h/κ. Compare the price of flipping one probe at the two target locations. For probe one the crossed difference is 2a·c, independent of e and the other probe. The second gives 2b·c. The measured current differences give **18d** for both. This cross-work calculation was added after the fringe comparison. The [scalar proof](Radius.lean) exhibits the cancellation.

Use the first probe at one record, 290–481, with the target marked. The phase difference conditioned on the target bit measures −k₀ per bond. The independent check 9σ from the Level 1 calibration predicts the result if the bridge convention and action are common. The changed-law control repeats the one-record calibration on its own sharp columns. No half-power point enters either input. The sign and size of the conditional phase are independently tested on the next bond and on the two-bond target. The sharp single-visitor electrical coefficient stays constant.

## What the fringe reads

The [record](records.json) has probability counts in `runs[].counts` indexed by time, detector setting and the eight outcomes, divided by 10¹². The first two bits label the probes and the third the target. For Z read the location, with bit zero for the charged left endpoint. For X and Y read blank versus all other outcomes on the strict inverse with analyzer phases 0 and π/2. Use sign + for zero. These are fresh matched copies under continuing records. The marker bank retains the private location in a register unavailable to the inverse. Every charge and detector outcome counts.

For a single probe keep both locations of the other on separate reports. The first complex amplitude is ⟨X⟩ + i⟨Y⟩. For both probes form the sum and difference harmonics

~~~text
A₂ = ⟨XX−YY⟩ + i⟨XY+YX⟩,
A₀ = ⟨XX+YY⟩ + i⟨YX−XY⟩ .
~~~

These select the 11 versus 00 and 10 versus 01 matrix elements respectively. Each has unit length on each sharp target. This is checked separately. The two-probe term in H and the compensating charges give phases common to the two possible target locations in each harmonic. After t records, changing target side therefore rotates the amplitude by −m k₀ t d for m = 1, 2 or 0. The two individual gradients have equal sign. With the target unresolved, the amplitude is their equal probability average. Its power relative to the sharp reading is

~~~text
P = |(1 + exp(−i k d))/2|² = cos²(kR),     k = m k₀ t .
~~~

The probe scale k is the measured phase change per shift of the target. The first half point is π/(4R) on the first lobe. Only integer t is directly sampled. The harmonic choice changes k at an identical wait and the wider target changes P at identical k. The phase wraps at longer waits. This is a characteristic function of charge location, with no extrapolation to a physical wave number beyond the finite ruler.

## Separating a classical mixture

A follow-up on the same data uses one probe A and the target B, grouped by the other probe's sharp report. For each group measure

~~~text
W = hypot(⟨XZ⟩,⟨YZ⟩) + hypot(⟨ZX⟩,⟨ZY⟩).
~~~

On any product the bound is one by [Cauchy on the two Bloch vectors](Radius.lean). Convexity gives the same bound for mixtures. Both groups are included with equal weight. In the unmarked two-pair amplitude the first norm is half the distance between the two sharp probe fringes. The second is the reciprocal comparison with the same phase difference. Therefore W = 2|sin(k₀tR)|. A target location mark removes the second norm and leaves all probe-only harmonics intact. The [independent density check](test_radius.py) also computes the negative eigenvalue of the partial transpose. These implications require the readout to implement the indicated tensor-product measurements on the logical alternatives. They do not exclude a detector with unaccounted coherent interactions.

The largest replay discrepancy across 1,980 joint comparisons is below 1.5 × 10⁻¹⁰ in powers and witness values. At 10⁻¹² absolute error per reported outcome the smallest denominator of a conditioned mean is 1/4. With two selected outcomes the signed mean changes by at most 4 × 10⁻¹²/(1/4−2 × 10⁻¹²). Four or eight outcomes have proportionally larger denominators. The four constituent means of a harmonic give amplitude error below 7 × 10⁻¹¹. The two single-probe reference arguments together change by less than 5 × 10⁻¹¹ radians. At d ≤ 2, t ≤ 19, m ≤ 2, the phase error is below 4 × 10⁻⁹. The 10⁻⁸ comparison allowance covers those count errors with the exact balanced openings and ruler. There is no claim of physical sample precision.
