# What changes when a contact is measured?

[The seven receivers](README.md) · [First placement](glue.json) · [Registered source of evidence](../../../cloud/RESULTS.md) · [Second test plan](FORECAST.md) · [Step theorem](SignedSteps.lean)

**2a · A direct observable.** Two named homes at the ends of an offered contact can compare incoming loads and opposite electric changes if they meet. We test whether the displacement decoded solely from the first-receipt readings remains local when they do. Whether the pair met is a separate question. A distance bound on accepted contacts need not predict acceptance.

**2b · A shared position.** All seven observers can reconstruct one another's version readings from their own count and three common differences. The second map below assigns strictly positive bounded displacement to every attended contact on the overlap. Of 152,773,440 names only 78,304 different displayed positions occur. They lie on six parallel lines. Recovering the versions and the contact bound therefore supplies much less than a spatial continuum.

## A check outside the fitted distances

Use the [same Level 202 manifest](../../../cloud/receipts/level202-r13952/manifest.json) SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. Among mutually offered neighbours with both names in the seven journals retain the lower offset first. Pair names come from the supplied list of possible contacts. A non-sentinel current records attendance. We check separately the attended zero readings, attended nonzero readings, and declines. This is an archive check on one shot with no random sampling.

The [three-ring panel](central.json) gives 17 attended contacts at four-coordinate distance 1 and four declines at larger distances. Twelve of the 21 contacts have neither endpoint among the seven receivers. Four attended contacts have zero separation in the spatial quotient. The [full overlap](contacts.json) rejects the initial rule as a universal local chart.

| Direct record | Offers | First four-coordinate distance over 1 | Alternate placement over 1 | First spatial distance 0 |
|---|---:|---:|---:|---:|
| Decline | 26,766,710 | 16,545,744 | 16,546,016 | 1,898,134 |
| Attended, zero current | 169,238,451 | 8,412 | 10,478 | 19,642,258 |
| Attended, nonzero current | 32,610,454 | 1,496 | 1,881 | 3,769,492 |

The attendance test was outside the seven-distance fit. The first placement misses 9,908 attended contacts. Of those, 9,905 cross the change between three leading slots and fewer than three. On 1497368661 to 1497368694 the current is −4. Each of the seven counts changes by one, yet the reconstructed four-coordinate distance is 7,278. The opposite error also occurs. A decline can have unit separation. None of this contradicts the exact seven-receiver result, whose hypotheses do not specify those additional distances.

## A second chart from measured differences

Freeze a new reading on the same data [before counting the new results](FORECAST.md). This experiment follows the adverse finding. It tests a finite implication on the archive. The choice of weights has seen the structure of the data.

Write $a_i=t_{A_i}$, $b=t_B$, $b_-=t_{B^-}$, $b_+=t_{B^+}$. Form
$$
L_i=14a_i-(4b+b_-+2b_+),\qquad i=0,1,2.
$$
Each observer o records its own version and displays $(L(X)-L(o))/21$ in the maximum norm. The comparison requires pooled reports and a shared calibration of the anchors. Translations between observers preserve differences and compose. Every location is within the receiver's count ball, since each of the readings changes by at most the receiver's count relative to its home entry. The absolute coefficients sum to 21. [Replay](lines.py) · [Exact results](lines.json)

### Inverse on the archive

Add back the receiving observer's offset and undo the scale. Let $u=b_--b$, $w=b_+-b$. Each is a measured sign. The integer $e=u+2w$ is one of $-3,-1,1,3$ and satisfies $e\equiv -L_i\bmod 7$. Thus the three differences give both far signs and
$$
h_i=(L_i+e)/7=2a_i-b.
$$
Each B receiver obtains $b$ by subtracting its offset $0,u$ or $w$. Receiver Aᵢ obtains $b=2a_i-h_i$. At C the first neighbourhood gives $\min a_i=r-1$ for $r>0$, and all three $a_i=1$ at home. Thus $b=2\min a_i-\min h_i$ in both cases. Now $a_i=(h_i+b)/2$. The only record with all three $a_i=1$ is C, verified on the whole overlap. For every other origin $r=1+\min a_i$. This returns all seven counts. [Lean verifies the sign recovery, difference bound and inverse identities](SignedSteps.lean).

### Contact result

On each attended link all three A versions change in absolute value by one. The B versions change by at most one each. These are individually checked facts. For every component the reverse triangle inequality and the triangle inequality give
$$
7\le |\Delta L_i|\le21.
$$
The [step proof](SignedSteps.lean) therefore puts each attended displacement between $1/3$ and 1. None vanishes. The control changes the near coefficient from 14 to 7, allowing cancellation in that same comparison.

| Record | Steps of 7 | Steps of 11 | Steps of 19 | Steps of 21 | Larger | Zero with control |
|---|---:|---:|---:|---:|---:|---:|
| Declined | 10,932,129 | 0 | 0 | 8,490,817 | 7,343,764 | 16,209,741 |
| Attended, zero current | 145,643,300 | 1 | 2 | 23,595,148 | 0 | 145,643,300 |
| Attended, nonzero current | 28,082,909 | 2 | 0 | 4,527,543 | 0 | 28,082,909 |

Entries are counts by the maximum of the three absolute changes **before** division by 21. Both the signed motion of a nonzero charge and a quiet service satisfy the step bound whenever the two ends can compare. The bound alone admits 19,422,946 declines. It cannot identify an appointment or a particle. A change in the code gain can eliminate the projected displacement while the same two receivers retain opposite current readings.

### Local rank and spatial extent

Relative to C, the three neighbours give the permutations of $(-1/3,1,1)$. Their determinant has absolute value $80/27$. But $L_i-L_j=14(a_i-a_j)$ is always 0 or $\pm28$. Only six transverse combinations occur. The other changes run along $(1,1,1)$. Rank at a single centre does not imply a volume filled at all scales.

This obstruction extends beyond the chosen linear map. With two clusters of three unit neighbours and far signs, a whole record of versions is determined by $r,b$ and five binary comparisons. At fixed $r\le R$ the triangle inequalities allow at most $2r+1$ values of $b$. This gives at most $32(R+1)^2$ distinct profiles up to radius R. A fixed finite menu of marks only multiplies this bound by a constant. No assignment from that individual report alone can distinguish order $R^3$ positions as R grows at fixed resolution. This counting argument does not apply when new baselines, longer histories or a calibrated origin label enter the comparison. A finite sphere need not populate the whole set of possible positions.

The [independent grouping](resolution.py) sorts integer encodings to avoid hash collisions. It gives the following [counts](resolution.json). A singleton identifies a name among this archive's alternatives given the indicated fields. The identifier is excluded from the comparison.

| Reading | Distinct answers | Singleton names | Largest equal class |
|---|---:|---:|---:|
| Three positions from L | 78,304 | 64 | 5,241 |
| Seven versions | 50,084,696 | 26,310,081 | 2,343 |
| Versions, slots and shared load | 68,509,263 | 45,782,309 | 1,703 |

For example the last comparison cannot distinguish 1363738768 and 1363739233. Both have versions (7261,7262,7262,7260,8999,8998,9000), slots (2,2,0,1,0,1,0) and load zero. The next question is which **additional measured record** can separate these origins.

## Replay

After the [stream and contact staging commands](README.md#reproduction), use the same directory.

```sh
python -B -m "$pkg.lines" "$scratch/rows" "$scratch/layout"
python -B -m "$pkg.resolution" "$scratch/rows"
```
