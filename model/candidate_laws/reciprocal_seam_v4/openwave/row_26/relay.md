# What moves on the two matching Level 4 junctions?

**A neutral group can change centre while keeping its three positive signals.** On the first prepared copy each input has the same arrival probability, about one in 1,024. On the second, changing the exchange sign of two positives changes the probability by a factor slightly above five. A single unread electrical record erases this distinction. The same record can raise or lower the subsequent work.

[Survey](quiet_stars.md) · [Rates](relay.json) · [Simulation](relay.py) · [Checks](test_transfer.py) · [Collider replay](transfer.mjs) · [Local singlet test](singlet_port.md)

## What comes from the sphere

Use Level 4, seed 2026120113 of `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Among 6,571 quiet contacts, 14 neighbourhoods have the required charges. Two also have the required loads. These two supply the **starting stock classes and contact order**. Their archived electric entries record changes. Neither the balanced absolute field nor the colour phases are in those reports. Both flights are simulated experiments on isolated copies with all other links fixed at zero and faces parked. A known fixed exterior would require subtracting its contribution to each face separately. The experiment uses the [registered tree](../../SPEC.md#the-local-comparison), with no simultaneous transverse update.

Number seats from the lower end, reversing the orientation of the second [survey entry](quiet_stars.json). The starting word is L,r,s,t,V,V. L is the lower, V a vacancy and r,s,t any three positive colour labels. Use the same [electric preparation and arrival test](transfer.md#first-experiment-on-a-prepared-copy) on both guides. The outward readings on 02,14,01,03,15 are −1,0,−1,−1,0 initially. On arrival they are 0,−1,1,0,−1. All observations use separate copies and every launch counts. A count on each holder's clock includes a wait.

| Seats 0 to 5 | Contacts at counts 1, 2, 3, 4 then repeat | First arrival |
|---|---|---:|
| 4182,4188,4313,4183,4177,4191 | 02 and 14, 03, 01, 15 | 9 |
| 4655,4653,4654,4652,4650,4645 | 02 and 14, 15, 01, 03 | 8 |

Both compact placements have zero circulation around every enrolled face. Even just faces 1416 and 1410 on the first or 1540 and 1542 on the second suffice to detect whether the release is in one of the two compact layouts. In field order x,y,z,u,v their zero readings imply x−y = z = u−v. The possible outer values are −1,0,3. If z vanishes, equal pairs give duplicated charges including at both centres, impossible with only one lower. Each nonzero ordered difference is unique, giving x=u and y=v. The [two-layout argument](transfer.md) applies. Either one of these face sums alone admits eight layouts. A lower report at one centre distinguishes the two compact answers.

## A one-bit intervention

After count 4 record only the bit in the table, leaving alternatives within either answer coherent. Do nothing with the answer. A blank copy omits this operation. Compare to reversing the phase on yes without a record.

| Launch | Bit | Yes probability | First face used for the comparison |
|---|---|---:|---|
| 4182 | E₀₁ > 0 | .125085265 | 1416 |
| 4655 | E₁₅ < 0 | .250000000 | 1540 |

The yes probabilities hold for any colour input. Each link is visited once in this sweep. Each final charge layout fixes the net writes, hence the exchanges between unlike charges. Exchanges at equal charge act unitarily on the remaining labels. Write pⱼ = [g sin(wⱼ)/wⱼ]² with wⱼ² = g² + (j/216)² and g = π/4. Set x = p₈, q = p₁, u = p₃. At 4182 the lower must stay twice then move across 01, giving (1−x)²[(1−q)x+qu]. At 4655 a positive must stay on 14 and move on 15, giving (1−q)q.

Record the lower and the three positive charges at the receiving centre and its neighbours at the first arrival count. Use a symmetric or antisymmetric input under exchanging the first two positive labels r,s. A symmetric sum and the alternating singlet of three distinct labels have identical one-site charge and colour frequencies before launch.

| Launch and input | Blank | Record, both outcomes | Reverse yes phase |
|---|---:|---:|---:|
| 4182, either | .000976766 | .000488383 | 0 |
| 4655, symmetric | .004876823 | .004876823 | .004876823 |
| 4655, antisymmetric | .000975347 | .004876823 | .008778299 |

Absolute uncertainty below .0001 per rate suffices to separate the blank from the marked setting on the first layout and on the antisymmetric second layout. The differences remain predictions until tested with that resolution. In particular a positive pair sign alone cannot identify the whole colour triple. A [one-site test at count 5](singlet_port.md) bounds the full singlet weight.

## Deriving the two rates

Insert the count-4 field alternatives between the two products of native visit matrices. At 4182 just two writes contribute, (−1,−1,2,−1,3) and (−1,−1,−2,3,−1). Face 1416 gives +6 or −6. Both terms have the same amplitude and the same output in colour order s,r,t on seats 0,4,5. The incoming information survives in that permutation on the successful branch. Distinguishing the terms removes half the probability.

At 4655 the two relevant writes are (3,0,−2,−1,−1) and (3,−1,−2,−1,0). Face 1540 gives −2 or −1. With P sending r,s,t to t,r,s and S exchanging inputs r,s, the first term maps by c P S and the second by b P(I+iS). Multiplying the [contact factors](transfer.md#two-amplitudes-and-a-calibrated-intervention) gives

    |c|² = p₈ p₃² p₉ [q(1−q)]³,
    b/c = (1+i) h,          h = 1/[2(1−q)].

For the ratio only visits 1, 2, 5 and 6 differ. The opposing idle price changes at visits 2 and 5 cancel. The two transfer factors cancel against the other two. The remaining equal-colour-charge contact contributes exp(ig) cos g, the two stay factors contribute 1−q in the denominator. Equal-charge exchange versus staying gives the relative i. These formulas apply to repeated colour labels too, by combining their amplitudes before squaring.

For pair sign σ = ±1 and phase φ on the second term the rate is

    |c|² |σ + exp(iφ)(1+i) h (1+iσ)|².

At zero phase the ratio of symmetric to antisymmetric rates is (1+4h²)/(2h−1)² ≈ 5.00008948. Resolving the branch gives |c|²(1+4h²) on either sign. Phasing the first term by π is equivalent up to a common sign to phasing the second by π. The receipt includes eight phases per junction and the extremal rates on the six distinct-name inputs. The [independent replay](transfer.mjs) uses the Collider exchange columns. It includes repeated labels.

In each case the two count-4 electric squares coincide, at 16 or 15 respectively. Recording only the sum of squares at that time therefore keeps the interference in the first arrival. The tests refer to the two contributing amplitudes. The unmeasured flight has no record selecting either history.

### A common timing test on both guides

Let Q be the sum of the five electric squares. On fresh copies multiply by exp(iαQ) just after each count, including arrival. The two contributing paths have the same cumulative Q on each guide, 81 on the first and 74 on the second. These pulses therefore leave the rates unchanged. A pulse at count 4 alone also leaves them unchanged.

Instead pulse at 3 with α and at 5 with −α. In order of decreasing face answer at count 4, the two terms on 4182 have Q values 7 and 15 at count 3, then 16 and 16 at count 5. On 4655 the values are 15 and 15, then 6 and 7. The relative phase of the higher answer increases by −8α or +α. The [timing test](test_transfer.py) compares the complete arrival probabilities for arbitrary input superpositions with a single phase on the higher answer. At α = 7π/8 this cancels the first arrival on 4182. These are supplied phase operations at count boundaries. They leave the electric coefficient inside every visit fixed.

## Work before and after the mark

The chosen bit uses a link inactive on both sides of count 4. It commutes with both active generators, including their electric terms. Copying it ideally preserves **all** price probabilities on both of those comparisons when all outcomes count. The additional work at a later switch need not vanish. Use fresh copies to read the summed electric squares divided by 108 and the active odd exchange frequencies times π/2. The following entries subtract the unmarked preparation just before the named next visit, in radians per matched count.

| Launch | Counts elapsed | Visit starting | Symmetric sum | Alternating singlet |
|---|---:|---|---:|---:|
| 4182 | 6 | 01 | −.067973 | +.126982 |
| 4655 | 5 | 15 | +.104645 | −.094036 |

The two inputs give the same bit entropy at each junction. Its value alone cannot predict even the sign of the next change when the link returns. This excludes using the entropy of this one stored answer as the entire signed work source. The comparison supplies no price for constructing or resetting the pointer. For [gravity](../GRAVITY.md), identify the regional entropy variation, stress including supports and fixed-volume area response on the same measured geometry. A face sum at arrival, a stored bit and a conditional colour permutation supply different evidence. None fixes an absolute rest energy.

The [full guide](opposite.md) and the [returning pair with boundary reports](local_entropy.md) can both be tested at the same reference. The pair admits a perturbation with zero change of mean work and nonzero entropy slope.

[Commands](transfer.md#limits-for-an-energy-or-gravity-reading)
