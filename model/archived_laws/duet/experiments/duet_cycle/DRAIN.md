# Can repair alone set the payment?

Duet Cycle changes Duet Rate. The final law remains open. Use the [two trails](../../openwave/face_signal/AVAILABLE.md) on this rule with all other loads single. Keep both signs and every outcome. The preparation uses the known turns along each trail to aim the arriving singles at axis 4. The phase analyser stays native.

## 1 · Substrate

Give home 4 seven spare halves, each of the six interior homes one and home 5 one. Move the sign to cancellation. Ask faces 10, 7, 1, 0 to release to 4, 3, 1, 0 respectively. Retain the stable answers too. On A send two halves on each of the routes from 0 to 7, 1 to 17, 3 to 12, 4 to 13 and 5 to 14. On B send two each from 5 to 0 and 19 to 1. Use shortest paths, taking the least address at a tie. Check the same local ready probabilities on both preparations once settled.

## 2a · Observer measurements and effective fields

Drain the sphere to 1 by asking each home to pay its parent until empty, deepest homes first. Use the least address at a tie. Then pay from 1 to 5 until empty. Launch the entire collection from 5 using only the number of transfers it received. Count all waits. Use the distributed launch, zero twist and stops 1, 2, 4, 8, 16, 24, 32, 48, 64. Credit the packet to its measured receiver. Use 192 independent full preparations per route, sign and count. Seeds are [20261222,223,route index,sign plus one,count] with A first and zero based.

## 2b · Observer comparison

Withhold all records except the nine negative sign counts in each anonymous group. Compare all integer packets from zero to eighteen halves. Allow any fixed upper rate between the zero and two incident prices at every home after debit. Use the resulting interval of lowest frequencies and allow 0.002 absolute probability for all other modes together. Keep every packet consistent with exact two-sided binomial intervals at family error 1% over the 36 fractions. Compare with the transfers at 5. Check whether the sign readings recover the total stored work, the available part, or neither. Keep the two orientations tied if their probabilities coincide.

## Follow-up after the nine counts

The original sign reader retains 12 and 14 on both A preparations and only 4 on both B preparations. Keep this result. The endpoint bound in the original Duet work comparison already rules out 14 on energy grounds. To test the signals independently of that bound, add a fresh stop at 36 on every arm using the same seed convention. At 12 the predicted negative fraction lies between 0.0089 and 0.0937. At 14 it lies between 0.8453 and 0.9752. Use 192 new openings per arm. Recompute the simultaneous 99% intervals over all 40 fractions, allowing the same error on the new four as on each of the first 36. No further stops enter this comparison.

## What 5 received

The [run](drain.py) uses the native Duet moves and phase analysers with Cycle prices. Compared with the original [work comparison](../../openwave/face_signal/AVAILABLE.md), it supplies one further half at 5 and prepares the upper rays for the prescribed path. On a fresh contact the entering and leaving hands undergo inverse turns and exchange. If $F$ is the traveller's turn, start the next hand at $F e_4$. Start the traveller at the inverse of its ordered product of turns applied to $e_4$. Ready comparisons and the noisy energy answers act by scalars in the upper sector. The final strict sign is common to the pair. Thus each receiving single reaches the native phase analyser on axis 4. Every wait and every outcome remains in the records.

The 14 opening spare halves plus four halves of signed loads give 18. After settlement the load term is zero. The first trail has three written contacts after the four face releases, the second has seven. Each written contact costs two halves. After redistribution the spare halves plus incident squared writings are one at 4 and 5, two at 0, 1, 7, 17, 12, 13, 14 and 19 and zero elsewhere on both trails. Every upper rate and every uncharged reflection therefore agrees. This equality concerns the rates before collection. Earlier reports and the reserve transfers can distinguish the preparations.

For general settled singles the sum of the twenty local log drops from the blank rate, multiplied by 64, is exactly the total surplus in halves. Each contact contributes once at each end. The same total can be inferred from ideal one-step positive returns on separate uncharged releases, since the local probability is $(1-p_i^2)^2$. When only reserve offers are allowed, collecting from the leaves inward reaches the sum of the spare halves. Each successful transfer removes one half from a child, and the empty answer certifies exhaustion. No offer changes any written contact. Their contributions remain unavailable in this protocol. A different probe can free some of that work.

| Route | Sign at 4 | First nine stops | Negatives at 36 out of 192 | All ten stops | Transfers into 5 |
| --- | ---: | --- | ---: | ---: | ---: |
| A | −1 | 12 or 14 | 17 | 12 | 12 |
| A | +1 | 12 or 14 | 20 | 12 | 12 |
| B | −1 | 4 | 123 | 4 | 4 |
| B | +1 | 4 | 133 | 4 | 4 |

The [reader](available.py) uses only sign counts before opening the payments. These are intervals for the underlying probabilities. For example, 20 of 192 is above 0.0937 but compatible with 12 after counting uncertainty. The ten-stop calculation includes the four new samples at the stop chosen from the earlier ambiguity. Conditional on the original samples the new ones are independent. The union bound uses 36 fixed intervals and four intervals valid conditionally. The original nine-stop and combined analyses each have their stated coverage separately.

The two signs remain tied on all sign fractions. Reversal negates the writings, and their squares determine the prices. The 7,680 releases test these supplied paths. They do not estimate how often the paths occur without steering.

## Why the frequency bound works with unknown prices

Use the [projected operator](READINGS.md) at zero twist after debit. Let $p_+$ be the blank upper rate and $p_-=p_+e^{-2/64}$. On this domain $p_-\le p_i\le p_+$ and $0\le w\le18$. Put $L=I-P$, $\Delta=w/64$ and $K=\sqrt H L\sqrt H$. The unit vector $g$ proportional to $H^{-1/2}{\bf1}$ spans the kernel of $K$. With $D=\mathrm{diag}(\cos(p_i\Delta))-K$ the top eigenvalue lies between the smallest and largest cosines by testing $g$ and using $K\ge0$. Its frequency therefore lies between $p_-\Delta$ and $p_+\Delta$.

The second eigenvalue of $L$ in ascending order is $1-\sqrt5/3$. For example, the adjacency matrix of the three contacts has characteristic polynomial
$(x-3)(x^2-5)^3(x-1)^5 x^4(x+2)^4$.
Since $0.883<h_i<0.954$, the nonzero spectrum of $K$ starts above 0.224. This follows by exchanging the factors to use $\sqrt L H\sqrt L\ge0.883 L$. The diagonal cosines have spread at most $(p_+^2-p_-^2)\Delta^2/2<0.0024$. For a unit top eigenvector $f$, the eigenvalue equation therefore gives $\|K f\|<0.0024$. Its component perpendicular to $g$ has norm below $0.0024/0.224$. For $D$, the second eigenvalue is at most the largest diagonal cosine minus $0.224$, by restricting to $g^\perp$. The first is at least the smallest cosine. Thus the gap of $D$ exceeds $0.224-0.0024=0.2216$. The projection estimate uses the gap of $K$.

The ratio of the largest to smallest entry of $g$ is below $\sqrt{0.954/0.883}<1.04$. Its component perpendicular to the uniform launch has norm below 0.02 by subtracting the midpoint of the extreme entries. Thus the squared projection of the uniform launch outside $f$ is below $(0.02+0.0024/0.224)^2<0.002$. The total negative probability is a weighted average of $\sin^2(n\omega)$ over the eigenfrequencies. At every stop it differs by less than 0.002 from the lowest-frequency term. Taking the entire sine-squared range over the frequency interval, including interior extrema, bounds it without knowing the residual path.

The two JSON archives use route, sign and count order. Each panel holds the published negative tally and the full trials. A trial gives the starting index of the collection at 5, the detector address with 20 added for a negative result, then the offers. Each offer stores kind, contact or face index, choice, decision and answers in instrument order. The [checks](test_drain.py) compare the payments with the inferred values and independently evaluate the full response on the two profiles.
