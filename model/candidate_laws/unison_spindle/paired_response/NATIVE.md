# Can an observer detect the order of two operations on a moving mark?

**Yes for the two specified orders on unmodified Unison Spindle.** On 16 fresh settled level 2 spheres, receivers 0 and 319 can locate 1,201 vacancy arrivals and 781 double arrivals suitable for both tests. At those arrivals the signs favour turning the hand before carrying it across the link. A separate meter detects the signed contribution of the move. The test uses the supplied five-level hand, field, preparation, detector and probabilities. The final law remains open.

[Plan](PLAN.md#independent-check-on-the-unmodified-laws) · [Native runs](native.py) · [Detector](phase.py) · [Spindle receipts](spindle.jsonl) · [Independent Loom result](../../unison_loom/paired_transport/README.md) · [Replay](README.md#replay)

## 1 · Substrate

Use seeds $261002+1000k$ for $0\le k<16$. The native Spindle manifest SHA-256 is `feb9231136ad849355be36bf4606a1269b9f7e2bd3aa5d3053cc516f86d0fa14`. The Collider executed the full rule including agreement and delivery. Each receiver reconstructs both sides of the transfer from its inbox. The observers match the origin, the local write and the reciprocal appointment. The numbers below count each shared event once.

An odd pair contains a single and a mark, either a vacancy or a double. Keep a swap followed by another meeting of the same pair with no intervening transfer or meeting of like marks at either end. Require no earlier exchange or like meeting at the mark's source during this write. These restrictions give the departing hand a single crossing and locate the same mark when the two homes meet again. The arriving home reads a sign at the first close. Keep writes 3 through 52, through consent if earlier. This window matches the [phase reader](../clock.py) and the [separate intervention](README.md). Selection uses transaction words alone. At a hand read the law resets the hand. There is no claim of an enduring hand state or identity through a collision.

## 2a · Two readings on the same crossings

| Moving mark | Arrivals | Gain and interval | Reverse order | Omit transport | Loom free turn |
|---|---:|---:|---:|---:|---:|
| Vacancy | 1,201 | 0.985 [0.639, 1.332] | 40.82 | 368.96 | 65.63 |
| Double | 781 | 0.857 [0.430, 1.283] | 26.28 | 189.17 | 33.84 |

The last three columns are natural log likelihood ratios for the native sign law against the indicated change. Every comparison exceeds $\log(1000)$. The gain is in units of one transferred load. Both intervals include one and exclude zero. The controls differ in what the receiver should report on the **same recorded** arrivals.

**Charge comparison.** Let $f$ be the vector of selected transfers in one write, signed positive for a gain at the lower address. Let $D$ sum incident gains. The change of load from the initial preparation is $q$ at that close. The selected contribution is $s=Df$. Keep the other changes $q-s$ fixed. The next opening mean $O$ is absent from the controller at this visit. With gain $\beta$ the prediction is
$$
\mathbb E[DO]=q-s+\beta s .
$$
Here the expectation conditions on earlier repairs and the current allocations as specified below. In the native law the centre starts at zero. Each transfer adds exactly its signed gain and the loop forces have zero divergence. Thus $\beta=1$ by summing the update. A missing moving contribution would give zero. This uses the [native balance](../../unison_loom/BALANCE.md) and the same background convention as the [long tracks](../three_station/matter/TRACKS.md). It fixes no absolute value of electric charge.

Accumulate $T=\sum s^\top(DO-q+s)$, $U=\sum\|s\|^2$ and $V=3\sum\|D^\top s\|^2$. The estimate is $T/U$. The interval has half width
$$
\frac{\sqrt{(1+V)(\log(1+V)+2\log 1000)}}U .
$$
To justify this with a variable stop, expose the fresh opening **differences** and allocations before revealing the fresh mean errors. The two opening noises are independent with the same variance, so their Gaussian difference and mean are independent. Previous reports and current differences suffice to choose the retained crossings, including the intervening appointments at the next visit. The next mean has fresh edge variance three. This ordering of the analysis also works in the feedback trials, where future choices can depend on this mean. Conditioning on the full later history would break the argument there. The conditional Gaussian moment identity makes $\exp(\lambda(T-\beta U)-\lambda^2V/2)$ a nonnegative martingale for every real $\lambda$. Integrating over a standard normal $\lambda$ and retaining values below 1000 gives the interval. Keep the complete vector per write because incident edges share homes.

**Sign comparison.** Reconstruct the activation mask from the allocation words. At each seam the half-difference of the openings fixes the local port turn. Use the paired reports, first-turn link initialisation and the supplied link recurrence to predict the hand reaching the detector. The reader needs neither seeds nor a simulator checkpoint. On an isolated arrival use the local turn $T_a$ followed by crossing $U_{ba}$ from home $a$ to $b$. Compare $U_{ba}T_a$ with $T_b U_{ba}$. Here $T_b$ is expressed in the same forward direction, using the calibrated identification of the two home bases. For a backwards crossing use the corresponding adjoints. Hold all recorded local operations outside the crossing fixed. An earlier swap in a previous write would trigger a reset. Thus reversing every swap in the alternative predictor changes just this crossing on the retained hand since its last reset.

If $I_{ba}$ identifies the frames with $T_b=I_{ba}T_a I_{ba}^{-1}$, the difference equals $I_{ba}[I_{ba}^{-1}U_{ba},T_a]$. It vanishes for commuting operations in this calibration. Under independent changes of bases $G_a,G_b$, both products transform to $G_b(\cdot)G_a^{-1}$. Transform the preparation and detector too and every probability stays the same. This is the endpoint cancellation in [transport recharting](../../../../Lean/Screen/HolonomyInterference.lean#L200), written for columns. Reversal of an operation and traversal of an already evolving physical route are distinct. A later return need not encounter the inverse link.

Project the arriving hand onto the declared test mode. The comparison retains the prescribed squared-overlap sampler and reset. The identity-transport control drops the crossing matrix in the declared bases. The free-turn control replaces both Spindle rates by Loom's rule while preserving the other readings. [Two implementations](phase.py) check every selected probability using different link gradients, exponentials and free turns. They share the crossing convention. A [separate polynomial test](test_paired.py) checks this convention on a small settlement. The score allows $10^{-7}$ against the native prediction on each side of each likelihood ratio. Agreement at this tolerance is a numerical check, with no rigorous roundoff bound beyond the tested histories.

Given the comparisons and activation mask, signs use fresh draws and do not feed subsequent decisions. The simple likelihood ratio against each fixed rival therefore has expectation one under that rival. The threshold gives nominal risk at most 0.001 per comparison in the specified sampling model. Count the two gain intervals and twelve sign comparisons across both hands at most once each. Their union bound is 0.014. This excludes the specified rivals on the observed domain. It cannot exclude all possible commuting devices with different, inaccessible memory.

## 2b · Agreement and scope

The two deliveries share each active digest. The same assignments supply the transfer evidence for Loom, so the two gain estimates are one comparison. Both native laws allocate the spare load independently of the link field. The [paired feedback](README.md) is a separate instrument.

The count identity on these homes follows by adding the incident transfers and cancelling both copies of internal contacts. The Lean [regional continuity theorem](../../../../Lean/Screen/RegionalContinuity.lean#L102) uses a twelve-port update on a cell. Application to that internal code still needs the identification with these home records. The test establishes a conditional response of a measured hand travelling with the mark. It leaves the physical charge scale, source of the quantum rule, effect of the force on freely moving matter, proper time and rest energy open.

**Replay limit.** The portable link arithmetic reproduced every native reading and journal entry. Ordinary NumPy reproduced the load histories and every active sign in the declared window. Five longer Spindle runs had a total of 353 later sign differences, first at write 131. Each booking retains the count and first differing write. The late signs of those host runs are unsuitable as identical replays.
