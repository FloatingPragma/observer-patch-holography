# Can a shared signal arrive without either sender's bit?

**Yes.** In Janus Crossing, homes 13 and 16 can find out whether two distant authors agreed. Even their combined final books leave both individual answers ambiguous. In one preparation the receivers have to compare records. In a second each eventually knows the answer alone. Every home's difference counter ticks at exactly the same entries in the two experiments.

This changes the entropy of the complete records in a way that a sum of separate local readings cannot always detect. A comparison of one bit from each home suffices. The propagation comes from the supplied Crossing controller. It establishes no matter current, independent duration or gravity. [Janus](../janus/README.md) is the reference candidate. The final law remains open.

[Plan](CONTRAST_PLAN.md) · [Detector](contrast.py) · [Receipts](contrast.json) · [Checks](test_contrast.py) · [Entropy calculation](#which-entropy-changes)

## 1 · What changed

Use the [80-home chart](README.md) and equal zero openings. Write $a$ for the mask of negative first products at launch, $a+d$ for the second mask. Add bits modulo two. In the first arm $d$ marks the central children except home 3. In the second add $w=166064215997666033664$, bit zero first. No reflector acts.

The 20 changed addresses avoid the authors, the receivers and all their immediate neighbours. The [invisible changes](FREE.md#1--what-is-invisible-to-every-counter) include $w$. Thus the difference record changes by exactly $w$ at every position. Subtracting successive readings eliminates it. The tests verify this on all homes, including the ones with a changed initial difference. The extra four-home comparisons can still change because they depend on differences **between** neighbours.

## 2a · What reaches each book

Ask whether the first products at homes 74 and 76 agreed at launch. Their parity is $m=a_{74}+a_{76}$. Consider every $a$ possible. Supply the chart, preparation arm and local entry correspondence. Give each reader its own journal up to the stated entry, with launch at position 0. The final delivery is at position 11. For the pooled comparison put the two indicated prefixes together. This does not assign a physical travel time to the exchange of books.

The [plan](CONTRAST_PLAN.md) fixed these choices after a search on the equations. In each arm use 80 fresh releases to measure the response to each single launch. Calibrate on these records alone. Withhold the later 32 mixed launches per arm, keeping each index, seed and launch outside the detector. Score against the authors' actual products.

| First position revealing agreement | Home 13 | Home 16 | Books together | Correct answers on new mixtures |
| --- | ---: | ---: | ---: | ---: |
| First arm | Never | Never | 10 | 32 of 32 together |
| Second arm | 10 | 10 | 8 | 32 of 32 in each of the three tests |
| First arm, frozen comparison | Never | Never | Never | Calculation only |
| Second arm, frozen comparison | Never | Never | 8 | Calculation only |

“Never” means through the final delivery here. The frozen calculation keeps the counter and holds the difference in the interaction at its launch value. The earliest joint result in the second arm alone would miss this alternative. The two separate readers exclude it. The 64 mixed releases test a universal reconstruction, with no inference of a success rate from independent samples.

**How can we exclude a better decoder?** At fixed $d$ the [response](reader.py) is linear in $a$. Keep the home's first launch product and each received first product, plus the three relative request signs of each received word after launch. These are precisely the [incoming packets](arrival.py). They determine the second products because the difference history is fixed. They also determine every later product and routing bit the home writes itself by the local repair. All other delivered copies are of opening reports. Thus this list is a binary linear map $L$ of the launch. The 80 measurements give its columns. They agreed with the independently expanded response at every entry.

A parity is determined exactly when it vanishes on the kernel of $L$. If it does, reduce the measured packet list against the columns and read the parity on any solution. Otherwise add an invisible change that reverses the parity. With the same draws it leaves the **entire** available book unchanged. Indeed the retained directions are invariant under the [controller's reversals](FIELD.md), the local products and routing bits are the same, and these fix every controller operation on the same draws. This works even if the invisible change affects undelivered pages elsewhere. Independent ideal draws also give the same distribution in the two cases.

The [matched checks](contrast.json) compare complete journal prefixes, including requests, both answers, copies and local entries. The tests also transpose the measured calculation and check the ranks and hidden changes. At position 10 the separate and pooled ranks are 48, 55 and 63 in the first arm, then 58, 56 and 65 in the second. Even the final pooled ranks of 67 and 70 leave changes reversing both individual bits.

### One bit to compare

At the first joint success, split a row combination for $m$ into the contributions of the two readers. Neither contribution can be constant or equal to $m$, since neither reader can yet recover $m$. One home sends its answer bit. The other adds its own answer. Zero communication cannot suffice for that receiver over all launches. This is a calculation on records already in the two books. Delivering this extra bit is a proposed comparison.

As a follow-up the [two questions](contrast.py) were checked on the same held-out mixtures. The calibration supplies both questions without consulting the test labels.

## Which entropy changes?

**2b · Specify the ensemble.** Use independent ideal Janus draws. Take all $2^{80}$ launch masks with probabilities

$$
 p_r(a)=2^{-80}\left[1+r(-1)^m\right],\qquad r=1/2-\epsilon .
$$

This changes just the correlation of the two senders. It is the same kind of transfer as in the [Janus comparison](../janus/GRAVITY.md#change-only-the-agreement-rate). Here the comparison travels through the Crossing repair. The ensemble is a calculation, separate from the balanced test masks.

Write $l$ for the measured rank and $b=1$ if the parity is readable, zero otherwise. For $b=0$, an invisible reversal pairs the launches in every fibre. The entire local distribution is independent of $r$. For $b=1$, the two parity classes each have $2^{l-1}$ packet lists, uniform within each class. The probability of equality is $(1+r)/2$. In particular at the first joint success the two answer bits are individually fair, and their product in sign notation has expectation $r$.

**Count the complete words.** Remove duplicate copies by address, retaining every distinct page. The delivery rule fixes where to restore them. Each visible author contributes a prefix in each channel. Write $J$ for the number of such channel prefixes, and $K$ for ten times the number of distinct opening and launch words plus seven times the number of later words. Here a word contains both channels.

- Given the products and retained directions $R=xyq$, each channel has four first-sign triples with the required product. The six request axes have six free orientation bits at opening and launch. Later only the first three orientations are free because three relative signs are fixed. These give $4+6=10$ or $4+3=7$ free bits per word. The signed directions, request orientations and first signs fix the second signs. The [controller count](README.md#how-much-of-the-joint-reading-does-the-controller-supply) gives uniformity conditional on the axes and earlier inputs.
- The initial $R$ in each prefix is uniform on twelve directions. The next retained direction is straight with probability $1/6$. The five acute and five obtuse alternatives have probabilities $\alpha/6$ and $\beta/6$ each, where $\alpha=(1+1/\sqrt5)/2$ and $\beta=1-\alpha$. This follows from the [Janus service](../janus/MODULAR.md#the-three-finite-equalities), whose retained directions the controller leaves unchanged. Raw sign orientations are fair even given these directions, by antipodal symmetry of the fresh poles. The constrained orientations therefore carry no further launch information.

Take the angle sequence as a sector and include the parity only where readable. Write $S,A,B$ for counts of straight, acute and obtuse turns within the prefixes. Let $\omega=1$ if $b=0$, otherwise $\omega=(1+r(-1)^m)/2$. Each sector has probability $P$ and multiplicity $n$ given by

$$
 P=\omega(1/6)^S(5\alpha/6)^A(5\beta/6)^B,\qquad
 n=2^{K+l-b}12^J5^{A+B}.
$$

Every legal journal in that sector has probability $P/n$. The reference is faithful on this fixed support for $|r|<1$. Thus the [counted first-law implication](../janus/modular/Turns.lean) applies with $2\pi B_{\rm bulk}=-\log P$ and edge score $\log n$. The derivative of entropy on a zero-sum variation pairs with $-\log(P/n)$, and the change in sector populations paired with $\log n$ gives the edge derivative. This supplies the [three finite equalities](../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean#L121-L135) on this record algebra. The specialization here is a paper calculation. Choosing this sector has no independent geometric justification yet.

**Responses in nats.** Only the binary entropy term $b\,h((1+r)/2)$ varies. Its derivative at $\epsilon=0$ is $b s$, where $s=\ln(3)/2$. With $I=H_{13}+H_{16}-H_{\rm joint}$ the signs follow directly.

| Arm and position | Change at 13 | Change at 16 | Change together | Change of $I$ |
| --- | ---: | ---: | ---: | ---: |
| First, 8 | 0 | 0 | 0 | 0 |
| First, 10 | 0 | 0 | $s$ | $-s$ |
| Second, 8 | 0 | 0 | $s$ | $-s$ |
| Second, 10 | $s$ | $s$ | $s$ | $s$ |

The angle sequence alone has zero response at every fixed prefix. Dropping the readable parity while still assuming uniformity within angle sectors at $r=1/2$ would give an incorrect entropy derivative. The physical area, the stress and the choice of ball are open.

**Constraint on a proposed area.** In the first arm at 10 every fixed sum of separate book functions has zero change of expectation. If these books were a fixed-volume region and the joint entropy its relevant entropy, any such area would leave [stationarity residual](../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L102-L109) $s$ for every gain. Even a nonlinear function of the two marginal distributions is blind. A joint comparison escapes this exclusion. The experiment neither selects an area nor establishes that a physical source was added.

## Do the counters agree?

**2a · Angular check.** Count oblique turns in each receiver's own retained directions from its last launch page. Each next request has ten oblique ports out of twelve regardless of the previous direction. The controller can reverse the request but preserves its axis. Under independent draws the count through position $t$ has distribution $\operatorname{Binomial}(3t,5/6)$ per channel. The detector thresholds here are fixed by the calibration, independently of these turns. This calibrates the count to local page comparisons.

| Arm and position | 13, first | 13, second | 16, first | 16, second | Expected per column |
| --- | ---: | ---: | ---: | ---: | ---: |
| First, 10 | 783 | 777 | 780 | 803 | 800 |
| Second, 8 | 632 | 645 | 643 | 634 | 640 |
| Second, 10 | 794 | 802 | 800 | 801 | 800 |

Totals cover 32 releases per arm. Simultaneous 95% Hoeffding radii for the twelve **means** are $\sqrt{3t\ln(480)/64}$, at most 1.522 turns at 8 and 1.702 at 10. The union bound permits overlapping prefixes. The twelve measurements agree with the angular calculation.

**Follow-up calibration check.** At launch and positions 8 and 10 the difference counters read $(0,2,3)$ at 13 and $(0,5,6)$ at 16. The mean angular counts are $(0,20,25)$. Neither passes the [affine comparison](../../../Lean/Time/ClockComparison.lean#L168) on these local events. With zero fixed at launch, a single gain on readings $a,b$ misses at least one of the means by $|20b-25a|/(a+b)$ turns. The bounds are 2 at 13 and $5/11$ at 16. Using the simultaneous bands instead of the exact means still excludes errors of 0.33 turns or less in either channel at 13. The sampled bands need not resolve the smaller mismatch at 16.

These are two local instruments on the same replies. The angular count records turns made by the apparatus and has no calibration as work. It has no demonstrated relation to free motion or proper time. In particular the correlation transfer changes neither clock distribution at a fixed prefix.

## Replay

The [receipts](contrast.json) store SHA-256 hashes of pages and books by batch. The ten matched checks reuse calibration draws. Some invisible changes answer more than one question. Each such check counts separately in the replay. Use the [same kernel pin](README.md#replay).

~~~sh
python -B -m model.candidate_laws.janus_crossing.contrast
node model/candidate_laws/janus_crossing/collider.mjs "$LDC/docs/kernel"
~~~
