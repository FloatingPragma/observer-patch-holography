# Can an entire delivered book represent the experiment?

**2a · Observer measurements.** The [first test](PLAN.md) and [memory comparison](MEMORY.md) used the four earlier deliveries to check the input. This limits the represented experiment to the final detector. In the complete public book, $(u,v)$ and $(v,u)$ with $u\ne v$ are different with certainty even though their symmetric rays are identical. An event distinguishing them cannot have an input-independent effect on the represented qutrit. Changing only the last answer cannot repair this obstruction. A simple change to release can.

## One private comparison and one fresh public vote

At each pentagon run the actual circuit to its first successful majority. Use those signed filters for the detector as before. Keep just its answer $y$ at the addressed contact and commit nothing yet. Start a fresh vote at the next unused attempt on this same corner, retrying in the ordinary way. Let $s$ be its signed word at the address. Select a proper port rotation mapping the axis of $s$ to the axis of $y$ and reverse every sign if their polarities differ. Apply this one transformation to the whole fresh ring, then commit every measurement through the ordinary two-column actuator, transport and duplicate checks. The command at the address is now $y$. This requires the signed chart choice to be relayed around the corner. No earlier vote, retry count, frame selection or timing information is released.

The extra independent vote has a purpose. The final book must keep all five addresses, let two authors agree on each word, preserve the native relation among the words and convey no additional fact about the preparation. A global rotation of the **original** ring could not work. The dot product of its two endpoint directions would survive. This example does not prove a lower bound against all possible uses of the same randomness.

## Exact factorization

**1 · Substrate.** Under the ideal independent proposal law the next accepted vote is independent of every preceding choice. For a finite stopping index this follows by conditioning on each possible index and past. Almost sure termination permits summation. The [vote law](../return_vote/A3.md) $U$ is invariant under every common proper port rotation and simultaneous sign reversal. These act transitively on the 24 signed commands. Write $T$ for the target coordinate. Conditional on $s$, the alignment is a bijection from rings with $T=s$ to those with $T=y$, preserving their weights. Therefore the output law given $y$ is exactly $K_y=U(\,\cdot\mid T=y)$, even for deterministic tie breaking among rotations.

Among all laws on these rings with a prescribed target marginal $p$, the unique nearest law to $U$ in relative entropy is now generated directly. Indeed
$$
 D(Q\Vert U)=D(p\Vert U_T)+\sum_{y:p_y>0}p_y D(Q(\cdot\mid T=y)\Vert K_y).
$$
The second term vanishes precisely on the released law. This conditional minimum assumes the specified marginal. The comparator supplies that marginal, independently of the fresh vote. This argument alone does not establish all the A3 premises across scales.

**2a · Complete outcome.** Fix the preparation of one addressed pentagon and the apparatus on every other corner. The other votes are independent. Delivery and transport are deterministic functions of the released rings with no channel for their preparation times. Consequently the entire observable history $h$ of a named recipient has conditional probability
$$
 \sum_y K(h\mid y)\,p_y(u,v)
$$
where $K$ incorporates the fresh vote, other corners and transport. Its columns are stochastic, independent of $u,v$ and supported on disjoint records because the public target word identifies $y$. This also holds for the joint record of all recipients. There is one copy of the experiment, irrespective of how many homes receive the outcome.

Given detector effects $E_y$ the complete record effects are $\sum_y K(h\mid y) E_y$, positive and complete. Their weights follow from the independent comparator calculation. Reading the target recovers each original effect as a sum over a disjoint fibre. Thus the [ideal refinement result](BALANCE.md) extends to the whole released journal for one input, with all other preparations fixed. If a reader lacks settings, receives the private input, sees the number of attempts or learns about the discarded orientation through side information, this proof does not apply. Independent systems on other corners are fixed background experiments, with no assertion about entangled preparations. The final law remains open.

## Fixed audit

Use 512 fresh 20-home bookings from 23128001 through 23128512 with the [binary transverse comparison](SIGNS.md) at the direct setting on all twelve corners. Verify every release on both processing orders. The two authors, observer 3 and all other recipients must agree. Check that the entire signed ring can be read from observer 3's delivered words. Compare the signed direction of the target with that of its next neighbour in the fixed wiring order. Given any answer the [ordinary adjacency calculation](../return_vote/A3.md) predicts equality with probability $7/41$. Independent uniform neighbours predict $1/12$. Score the two likelihoods separately for each answer. Require a factor of 1,000 in favour of the conditional vote in all three groups. Report the two-sided exact binomial checks with a total allowance of 0.003. Keep all outcomes.

For an implementation control repeat the one-vote apparatus on the same booking. Target answers must be identical. This is a calculation comparing two runs. No paired run is required to read the public adjacency test. Check all 576 alignment pairs as permutations, including their action on oriented port data. The empirical comparison tests a consequence of the factorization. The independence proof relies on the absence of further public channels and on fresh ideal proposals.
