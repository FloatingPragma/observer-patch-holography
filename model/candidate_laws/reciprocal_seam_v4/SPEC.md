# Reciprocal Seam v4 · one additional use of an existing exchange

**What changes for the observers?** A and B can still book the original whole exchange and common port pulse. If they release their stocks instead, the same local exchange now contributes to the next comparison without anyone choosing a stock or ordering a move. Both electric readings change with the transfer. The electric price also affects the probability of transfer.

[Overview](README.md) · [Parent specification](../reciprocal_seam/SPEC.md) · [Dynamics](dynamics.py) · [Source check](source.py) · [Predicted reports](readings.json) · [Gauge tests](GAUGE.md)

## What stays fixed

Keep the [primary repair and bookings](../reciprocal_seam/SPEC.md#material-repair-and-booked-measurements), including the vacancy, five singles, determinant double, strict write, collar, quiet return, detector exposures, charts and reference. The [registration](candidate.py) retains every parameter of that protocol. The original booked comparison remains available without a release interval. The choice to study motion after release introduces no new stock, charge, port, spatial direction, mass, continuum or probe scale. The catalogue of measured excitations of the [parent law](../reciprocal_seam/OBSERVED_EXCITATIONS.md) remains evidence on that law.

Restrict the new operation to a small connected tree of enrolled bridges with at most three gateways per owner, fixed exterior and only vacancies and singles after preparation. There are no internal face cycles. Hold spectators fixed. The free comparison has no adjustable port angle. This implementation enumerates the finite support exactly and computes amplitudes numerically. It does not implement full spherical matter and transverse radiation together. In particular the price of an exterior held in common can be dropped only within one coherent sector. The [cell reference](CELL.md) explicitly pays its different exterior phases.

## The local comparison

Orient each shared link once. Use q = (0,1,1,1,0,−3) for vacancy and singles 1 to 5, in thirds. The parties report E and −E. On edge e the [old full exchange](../reciprocal_seam/electric.py) acts by

    Sₑ |a,b,E⟩ = |b,a,E + q(b) − q(a)⟩.

It preserves the charge minus the outward sum at each end. Applying it twice restores both readings, so Sₑ is a self-adjoint involution. With fixed exterior on a tree each word has unique internal readings. Subtract two proposed assignments and remove leaves in turn. Zero divergence forces the difference on each removed link to vanish. Thus the calculation can sum amplitudes at the same word without erasing a distinct electric history. Cycles would invalidate this argument. No flux cutoff is used.

For one disjoint set M of active contacts use the single update

    H_M = Σ_all internal e Eₑ²/108 + g Σ_e in M (I − Sₑ)
    U_M = exp(−i H_M),                    g = π/4.

The first term reuses the parent's declared electric factor h/(2κ) with h = 1/3 and κ = 18. Each link pays once per comparison, including inactive links. The second term uses the positive exchange generator. H_M is Hermitian. On an equal-price orbit the local operation after stripping its common electric phase is

    (I+S)/2 − i(I−S)/2.

The antisymmetric component has phase −i. This chooses one of the two square roots, conjugate to the +i convention. It matters for interference. Two such contacts give S. In the class exp(−ig(I−S)) with g positive, π/4 is the smallest value with this property. The choice to require two contacts, the sign and the rate are declarations. Setting g to zero recovers a stationary released label on this domain. The [earlier colour trial](../reciprocal_seam/openwave/law_design/README.md#a-candidate-operation-with-a-discriminating-experiment) changed selected primary columns. Here the original primary columns stay intact.

For unequal labels write Δ = q(b) − q(a), d = ((E+Δ)² − E²)/216 and w² = g²+d². Subtracting the mean leaves a two-by-two matrix with diagonal −d,d and off-diagonal −g. Its square is w²I, giving

    P(exchange at terminal count n) = (g sin(nw)/w)².

This is the isolated-contact formula. Identical labels have no distinguishable exchange. The rule conserves the inventory by construction. A common rest price per stock therefore drops out of every comparison here.

## Which clock and which order

Each participant appends a release record and counts its own subsequent continuing records, including a wait when its neighbour is busy. Compare the matched counts under the parent's [c3 and c6](../reciprocal_seam/SPEC.md#declared-construction). These are relative counts from release. The experiment supplies the alignment, sufficient record horizon and endpoint comparisons. The calculation does not derive a clock rate or extend a sealed home journal. No material location is measured in flight.

Take the agreed strict priority of the enrolled contacts. Give each contact the earliest layer after all earlier contacts that share either end. Repeat the resulting finite order. The priority orders visits and measures no duration. Repetition after release is a new schedule assumption. For a fixed finite horizon the remaining operations decrease by one at each execution. Inside a layer the active contact terms have disjoint endpoints, and an idle link phase commutes with any exchange on a different link. The product therefore factors into local operations. Changing dispatch inside the layer changes no terminal probability. An earlier immutable journal is never rewritten. Changing priority at a shared endpoint can change the answer.

Observer 0 is the central receiver. The [deposited Level 1 source](../reciprocal_seam/runs/manifest.json) supplies 80 owners, 105 enrolled edges and priorities 6 for 16–12 and 25 for 0–16, matched at both ends. Use A for the first exchange and B for the second below. The other enrolled neighbours of 0 are held outside the trial. The experiment uses fresh loads and fluxes. The archived loads at 12,16,0 were 2,1,0. The strict trial uses 2,0,0.

* Release `20261203-electric-seams-v1`, Level 1, seed `2026120113`.
* Mounted manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.
* Deposited and mounted archive SHA-256 `7d8e08e1537ba838aebe0c90dc107acd0b1048e784758bcff4c1a42f4b3c0a1e`.

### Protected records

Keep the [versioned home journal](../reciprocal_seam/experiments/causal_order/VERSIONED_REPAIR.md) unchanged. Fix the mutually enrolled graph, gateway order and home seals. Two histories agree when all versioned origins, values, selected suppliers and seals agree. In a transaction an unsealed owner appends the new origins from the previous neighbour versions using the least available slot for ties, or seals if nothing is new. A sealed neighbour supplies its last version. Every accepted update consumes at least one missing reachable origin or one remaining seal. Their total is a nonnegative integer. Distinct enabled owners write different journals and read immutable versions. Their updates commute. Two choices at the same owner have identical inputs and result.

While an unsealed owner remains, one with least current version can advance. By induction, version r contains exactly the origins within r contacts. An empty next shell leaves no farther reachable origin. A complete and sealed journal is therefore exactly a normal form, and all allowed dispatch orders give identical protected records. The [test](test_records.py) replays the parent engine on the archived and fresh preparations. Ascending and descending dispatch agree on the archived input. Distance compilation and descending dispatch agree on the fresh one. Reading the latest available versions instead changes the first update of observer 0 from 4 origins to 80 when the order changes.

This proof covers the primary records. The release calculation takes copies of the chosen preparation and adds separate comparisons. The indefinitely repeated release is outside the terminating repair relation.

## Three terminal comparisons

All values below are calculated Born probabilities. Use separately prepared copies for incompatible readings. The [runner](runner.py) lists joint outcomes with both signs of every shared flux. The finite tests compare absolute errors down to 10⁻¹². Stored probabilities replay within 2 × 10⁻¹¹. These tolerances measure numerical agreement.

1. **Feedback on 0–16.** Use the [balanced bridge preparations](../reciprocal_seam/openwave/row_23/closed_price/README.md). Put a negative lower at 0 and a colour at 16. Hold a colour at 12 or move it to 11, retaining the compensator at 3. The two possible readings at 0 are −2 and +2 in the first case, −1 and +3 in the second. After two comparisons 16 reports the lower with probability 1 or .997778109. An instrument resolving each probability to ±.001 could distinguish them. After one comparison the second preparation raises mean electric work by .22211619 while the exchange contribution falls by the same amount. This changes an initial field and its compensation, with no measurement of running coupling.
2. **Motion after a strict opening.** Place a double at 12 and vacancies at 16 and 0 with outward readings (3,3) in order A,B. Three exterior colour charges balance the source. Apply `repair_terms(0,6,3)` on 16–12. The two private collar alternatives have equal weight and give the same normalized release. Keep the weak partners and the shifted link coherent. Observer 0 reports the lower with probability .236602139 after two comparisons and .316510024 after four. Mark the location at release on an unread copy and the latter becomes .435447837. The old quiet service leaves 0 vacant. These predictions include every attempt.
3. **Range of one comparison.** Start the lower at 0, colours at 16 and 12 and links (−1,−2). The first nonzero lower report at 12 has probability .249880716 at count three. For a sharper control replace the lower with colour 2 or 3 without changing any other label or internal field. The balancing exterior is the same in both colour trials. The probability of colour 2 at 12 is zero in both after one layer. Exponentiating both overlapping exchanges at once instead gives (7−4√2)/18 or zero. A finite range of generator terms alone cannot guarantee a one-neighbour update. [Independent path formulas](test_independent.py) · [Conditional scalar identities](Path.lean)

## Switching contacts

Compare the squared shared electric readings and the signs ±1 of the full exchanges on fresh copies. The signs require a calibrated interference measurement. In the [bridge work units](../reciprocal_seam/openwave/row_23/closed_price/README.md) use

    W_M = Σₑ ⟨Eₑ²⟩/18 + 6g Σ_e in M (1 − ⟨Sₑ⟩).

This is 6⟨H_M⟩. With the same M on both readings, all moments of its generator are conserved because H_M commutes with its exponential. When M changes, the old and new exchange contributions refer to different comparisons. In the path record, `start` and `end` keep M fixed and `switch` compares adjacent choices of M at the same boundary.

**Can a fixed sum over both pairs work?** Look at complete cycles, always just before A acts. With colour 2 at 0 and colour 1 elsewhere, the changes in 1−⟨A⟩ and 1−⟨B⟩ are (1/2,0). With the tag at 12 they are (−3/4,1/2). Electric readings and inventory are unchanged. The first trial adds 3π/4 to the proposed sum, the second subtracts 3π/8. Three identical colours give zero change. No nonzero choice of constant weights on these two exchange terms survives both tag trials.

**One more reading on the same contacts.** Compare doing nothing with the ordered full exchanges BA, on a separate copy after the wait. The difference of probabilities for (I−iBA)/2 and (I+iBA)/2 gives Im⟨BA⟩. Their effects sum to identity. For constant electric price across the orbit the period, up to common phase, is T = (I+iB)(I+iA)/2. Then

    N = (T−T†)/i = A+B+i(BA−AB)/2
    ⟨2I−N⟩ = 2−⟨A⟩−⟨B⟩+Im⟨BA⟩.

T is unitary and commutes with N. The added term restores a conserved cycle reading, with the relative weights fixed by the two tags. Reversing order changes the sign. [Lean checks](Switching.lean) establish the algebra given the swap and phase hypotheses. The two probe drifts are separately checked in [the tests](test_records.py).

**Charged challenge.** Use the same negative launch as in the range test. The field plus 6g⟨2I−N⟩ reads 4.990166758 at counts zero and two, then 4.720688955 at four. A single cycle on this launch would miss the failure.

### Which repairs of the work comparison are excluded?

Write x,y,z for the lower at 0,16,12, including the correct link and other stocks. A exchanges y,z and B exchanges x,y. In this basis the electric phases per comparison, less the common 5/108, are (0,0,2t) with t=1/27. Use w²=g²+t², C=cos w, s=sin(w)/w. On y,z the first layer has entries

    u = exp(−i(g+t))(C+it s),    v = exp(−i(g+t)) i g s,
    r = exp(−i(g+t))(C−it s),    matrix [[u,v],[v,r]].

The second layer mixes x,y on resonance and multiplies z by exp(−2it). For a reading K to be conserved on every coherent preparation, it must commute with this period U. Allow any real diagonal F and real coefficients in

    K = F + a(I−A) + b(I−B) + c Im(BA).

Here Im(V) = (V−V†)/(2i). The xx entry of the commutation condition gives b(u−1) + ic(1+u−v)/2 = 0. As a pair of real equations its determinant is

    (g s/2) [sin(g+t) − (g+t)s] < 0.

Indeed 0 < w < g+t < π and sin(r)/r decreases strictly there. The numerator r cos r − sin r of its derivative starts at zero and has derivative −r sin r. [Lean](Switching.lean) checks the determinant identity and sign given normalizations and this strict inequality. Thus b=c=0. The xz equation reads v(Fₓ−F_z−a)+ua=0. Since u/v=t/g−iC/(gs) is nonreal, a=0 and Fₓ=F_z. The xy equation then gives Fₓ=F_y. Only constants remain.

**Can the other phase of BA help?** Add Re(BA). Now the menu spans every Hermitian linear combination of permutation words and address projectors on this three-address sector. The third transposition is I+BA+AB−A−B here. Up to a constant the six independent readings are

    P(x), P(y), 1−⟨A⟩, 1−⟨B⟩, Im⟨BA⟩, Re⟨BA⟩.

Compare them before and after a period for x, x+y, x+iy, x+iz, y+z, y+iz, each normalized with its own matching electric amplitudes. The six probes are an exploratory choice from sharp and paired inputs. A single launch gives one linear constraint on the weights, so six are minimal for rejecting all six weights by this test. The [records](readings.json) include both readings for every preparation. The [independent interval calculation](test_cycles.py) evaluates the two local rotations and encloses the determinant of changes between .0001565653 and .0001565654. The equal-charge control has two null directions. For the charged trial the smallest calculated singular value is .008359. A maximum absolute error below .001 in each *change* gives a matrix error at most .006 in spectral norm, small enough to distinguish full rank. No finite-count accuracy is assumed here.

This excludes a fixed linear combination on that charged preparation family. It leaves open other observables, including phase-sensitive electric comparisons, the cost of the schedule and readings involving a controller.

### What a complete cycle can still predict

As a test of the instrument, supply a coherent alternative between idle and the actual two-contact period U. Use matched clock records and erase any mark of that choice. On separate copies measure the real and imaginary signs of the overlap with U. This comparison includes the changing field phase. It is stronger than a word of full swaps.

Require a conserved Hermitian reading to agree on x,y,z with the three **sharp** field-plus-both-exchange means. Use columns I, Re U, Im U. Their three sharp readings have determinant .035969066. The [independent calculation](test_cycles.py) encloses it strictly above zero. A unitary with fewer than three distinct eigenvalues could supply at most two independent such columns. Hence U has simple spectrum and these three commuting observables exhaust its Hermitian commutant. The sharp prices fix a unique cycle reading on this sector.

| Additional launch | Predicted cycle reading | Separate pair sum at launch |
| --- | ---: | ---: |
| (x+y)/√2 | 3.851078172 | 2.633972268 |
| (x+iy)/√2 | 4.990166758 | 7.346361248 |

The second launch is the image of x after a period, up to phase. Any invariant must give it the price of x. The [runner](runner.py) tests both predictions at counts 0, 2 and 4. Conservation of a function of U is automatic. Its identification with physical energy requires an independent comparison such as work exchanged with a calibrated reservoir on those two launches. The sharp calibration and coherent control are supplied. The coefficient fit and conclusions apply only to this path. No additional dynamical law has been introduced.
