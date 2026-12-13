# Do three neutral uppers stay close after release?

**On this finite preparation the probability that both internal gaps contain fewer than 70 vacancies is at least .807282 at every alternating stop through count 100.** At count 100 with whole swaps the same probability is .226563. This lower bound on the calculated probability applies at each chosen stop on fresh preparations. It does not assign a trajectory or promise that every triple survives.

[Exact sign sums](trio.json) · [Calculation](trio.py) · [Checks](test_trio.py) · [Priority conversion](INVARIANT.md) · [Local prices](../../research/tie_price/README.md) · [Independent-fragment inequality](../../research/tie_price/BOUND.md)

## The preparation and two readings

Use the [457 enrolled sites](../local_energy/binding.json) in path order starting at 1557807087. Give three sites neutral uppers and all other sites vacancies with zero electric readings. Count each participant's continuing records, waits included. The alternating experiment visits even-start bonds and then odd-start bonds, repeatedly. It supplies a matched clock and a fixed exterior. The registered priority schedule requires the separate preparation and detector conversion below.

For cell k = 0,…,99 put the first upper at 104 + 2k + p, p = 0 or 1. Choose each intervening gap from 0 through 23 vacancies. At relative sites x = (p, p+1+g₁, p+2+g₁+g₂) use the [three-tag amplitude](../../research/strings/README.md#finite-relative-norm) at t = (1+√10)/2. Multiply by (−1)ᵏ sin[π(k+1)/101]. The precise source rounds the real and imaginary parts of the relative amplitude and the positive sine separately to multiples of 2⁻²⁰, then normalizes the product. The receipt hashes the defining integers. The fast mode motivates this input. No exact velocity or sharp momentum is assumed for the resulting finite packet.

* **Sign price Q.** On each triple of successive sites, start from the end on the active bond. On fresh copies measure its odd exchange sign. Separately apply the half exchange there and measure the other bond's odd sign. Add the first probability and twice the second across all triples. These are the [two local sign banks](../../research/tie_price/README.md#the-comparison). If A,B,C are the three amplitudes distinguished by the position of the minority occupation in that order, the two probabilities contributed for this exterior are |A−B|²/2 and |(1+i)A+(1−i)B−2C|²/8. A uniform triple contributes zero. The scalar used below is the mean Q = **1.3339472437**.
* **Translation Z.** Compare leaving the packet alone with shifting every occupation two sites to the right. A controlled cyclic permutation by two on this path can be composed from two descending sequences of adjacent full exchanges. Match the two arms' records and erase all marks of the alternative. With the control initialized and read in the plus basis, twice the plus probability minus one is Re Z = **−.9995162823**. This coherent control and its phase reference are supplied. The guard keeps all occupied sites away from the wrap. Equivalently on the input, Re Z is minus the adjacent autocorrelation of the sine weights divided by their squared norm.

Only zero- and one-cell autocorrelations enter Q because a local density shifts the first occupied site by at most two. The calculation sums complete local alternatives with integer products, including zero extension at the edges of the packet. A separate test applies the expanded density directly on one and two cells, sufficient to fix the full quadratic form on this envelope. Probabilities for the gap test use ordinary final occupancy reports on separate copies. A charge-only detector cannot distinguish the upper from a vacancy.

## Turning these measurements into a probability bound

On the infinite alternating path let Q also denote the sign operator and C the positive Fourier multiplier c = |cos(K/2)| for translation through a two-site cell. Write q = ⟨Q⟩. The [conservation proof](../../research/tie_price/README.md#why-the-sum-survives) takes Q to the opposite stagger after one layer. Translate the coordinates by one to apply the same bounds there. Two-site translation commutes with every layer. Both input readings therefore apply at arbitrary finite stops with the indicated stagger. By Cauchy, ⟨C⟩ ≤ √[(1+Re Z)/2].

The [translation inequality](../../research/tie_price/BOUND.md#translation-comparison) gives Q ≥ (4/3)(1−C). On two independent groups of sizes one and two the [split inequality](../../research/tie_price/BOUND.md#independent-fragments) gives

    Q_split ≥ 2(3−√(5+4C)) ≥ q* − 4C/√5,    q* = 2(3−√5).

Use the tangent at zero in the last step. To pass from that independent channel to actual detector gaps choose R > 2 and put

    θᵢ = (π/2) clip[(gᵢ−2)/(R−2), 0, 1],
    f = (sin θ₁, cos θ₁ sin θ₂, cos θ₁ cos θ₂).

The components are multiplication operators, with Σ fᵢ² = 1. They commute with simultaneous translation. For f₁ the first gap has at least three vacancies on its support. Extend the ordered triple by zero into the product of the first tag and the last two. Every price triple touches at most one group there. All matrix elements within the support, including diagonal terms at its boundary, equal those of the independent sum. This inclusion also preserves the simultaneous translation, hence C. The same argument on the second gap applies to f₂. Use the universal bound for f₃. Since f₃ vanishes wherever either gap reaches R, its squared norm on the packet is at most the desired probability.

### Error from separating the readings

The difference Σ fᵢ Q fᵢ − Q has entries Qₓᵧ(f(x)·f(y)−1). The spherical parametrization has derivative of norm at most one in angular coordinates. Consequently

    1−f(x)·f(y) ≤ π² ‖g(x)−g(y)‖² / [8(R−2)²].

Every off-diagonal term of a binary triple density D/2 has modulus √2/2. It moves one occupied site into a vacancy a distance d = 1 or 2. The squared gap change is at most d² for moving an outer tag and 2d² for the middle one. If the move jumps over another tag, two adjacent ranks each shift by one in the same direction and the squared change is at most two. For each tag, summing d² over the other two positions in each of its three possible triples gives at most 5+2+5 = 12. The absolute row sum is thus bounded by

    E_R = (√2/2) × 48 × π² / [8(R−2)²] = 3√2 π²/(R−2)².

Hermiticity gives the same operator norm bound. A coarser check counts at most nine nonempty triples, absolute off-diagonal sum at most 5/2 per triple, and each gap changing by at most two. It gives 22.5π²/(R−2)².

Combining the three lower bounds with the upper localization error, using 4/√5 ≥ 4/3 throughout, yields

    P(g₁<R and g₂<R) ≥ 1 − [q − 4/3 + (4/√5)√((1+Re Z)/2) + E_R] / (q*−4/3).

| Vacancy cutoff R | Guaranteed probability |
|---:|---:|
| 30 | .579277 |
| 50 | .760408 |
| 70 | .807282 |
| 90 | .826037 |

Rational upper bounds on the square roots and π give the displayed rounded-down results. At R = 70 the coarse estimate alone gives at least .606959. Increasing q by .001 and Re Z by .0001 for a sensitivity check still gives at least .788053 with the sharper estimate.

## Finite horizon and control

Initially all occupied sites lie in indices 104…351. Each alternating layer moves a reply by at most one site. Through 100 layers the support is inside 4…451 on the 457-site path, with room for every sign triple and the translation. Infinite-path comparisons therefore apply exactly through 50 alternating sweeps. The [priority conversion](INVARIANT.md) concerns the same sweeps with an inverse prefix at preparation and a forward prefix at detection. Those are supplied operations. The actual enrolled clock counts its own layers per sweep. The [direct release](RELEASE.md) gives the spread allowance and raw positions at the matched counts.

Replace every half exchange on the alternating path by a whole swap. Each initially even site moves right and each odd site left at every layer. Identical parities preserve the initial gaps. For mixed parity at count 100 the extreme distance is at least 200−48 = 152, exceeding the 140 allowed by both gaps below 70. Summing the weights of the same-parity inputs gives **17793445057/78536495812**. This control uses the same detector, includes every reply and assumes no in-flight tagging. The result establishes a finite compactness probability for neutral uppers. Quark identities, baryon binding and an absolute energy calibration remain open.

## Replay

Level 202 wiring on release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Omit `--mounted` for deposited inputs.

    .venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.openwave.calibration.trio --mounted
    .venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/calibration/test_trio.py
