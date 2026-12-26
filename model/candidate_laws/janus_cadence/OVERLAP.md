# Can neighbouring patches keep different rates?

**A local success cannot extend to all twelve patches with these clocks.** Suppose each patch keeps its period-five reading or repeats each sample twice. Fix the choices before launch. If the readings come from the same words and must work for every launch, all twelve choices must agree. This restriction applies even to a nonlinear rule with arbitrary memory.

This is a finite calculation for [Janus Cadence](README.md) on 80 homes. Janus is the reference candidate and the final law is open. The calculation uses the [two mask equations](TIMING.md#2a--select-two-readings), not a new sphere run. Each patch pools its members' replies at a common local position after launch. A different match of events, a different field or a restricted launch ensemble can change the conclusion.

## 2b · One relation suffices

The sixty rotations of the contact chart carry the patch at 0 to twelve patches. The five homes on the same pentagon give the same mask. For each distinct patch write $v_i$ for its first mask and $L$ for the binary Laplacian. Every home occurs zero or twice in their sum. Thus the product of the twelve readings is positive at every position, whatever writes the records.

Let $x$ be the launch and $y$ the next column of products in bits. The proposed change at patch $i$ is

$$
v_i^\top(y+x)=r_i(Lv_i)^\top x ,
$$

where $r_i=1$ for immediate and zero for repeated. Add the equations. The left side vanishes. For the right side to vanish for all $x$, the selected $Lv_i$ must sum to zero. The [rank check](test_overlap.py) gives eleven independent vectors among the twelve, so only the empty and full choices work. In particular no amount of contact memory can meet a mixed demand on these readings. The two measured patches are disjoint. The other ten need not follow either rate in that experiment.

## How many launches can pass?

Keep both components $v_i,Lv_i$ and put the 24 masks into the rows of $M$. A proposed change $M(y+x)$ must lie in the image of $M$. Write $R$ for the diagonal matrix repeating each $r_i$ twice. A basis of relations $N$ between the rows gives the exact compatibility condition

$$
N R M L x=0.
$$

Here $M$ has rank 16. For a fair independent launch the chance that *some* next column works is $2^{-q}$, where $q$ is the rank of $NRML$. A real repair can do worse. The [enumeration](overlap.py) uses all 4,096 assignments.

| Immediate patches or their complement | Assignments at the smaller count | Rank and number of assignments |
| --- | ---: | --- |
| 0 | 1 | 0 on 1 |
| 1 | 12 | 2 on 12 |
| 2 | 66 | 4 on 66 |
| 3 | 220 | 6 on 220 |
| 4 | 495 | 6 on 75, 8 on 420 |
| 5 | 792 | 6 on 12, 8 on 780 |
| 6 | 924 | 8 on 924 |

For a single exceptional patch the relations on the two components alone require both of its launch bits to vanish. A fitting exception then has a quiet clock. With six immediate patches at most one launch in 256 can fit, even before testing the next position.

## Can correlated launches keep all the clocks active?

**All twelve can agree with their forecasts for six readings. None of the sixteen openings below allows agreement for seven.** Here a clock is active when its launch pair is nonzero. We test every launch, allowing the proposed rates to depend on that launch. The bound concerns the period-five readers above.

First ignore the contact law. Let $p=Mx$ and let $U$ be the image of $M$. Applying $L$ to a launch acts on each pair by $J(a,b)=(b,a+b)$. Thus $JU=U$ since $J^3=I$. If $s$ selects the slow patches, write $p_s$ for the reading with the other pairs set to zero. The first change is possible exactly when $p_s\in U$. Indeed the fast part must give a change $J(p+p_s)$ in $U$. This condition also suffices for arbitrary shared columns throughout both cycles. Apply the ordinary period-five sequence to each part separately, repeating samples on the slow part, then add. Each part stays in $U$ because its successive values are the initial vector, its image under $J^2$, zero, then those two nonzero values in reverse order. A preimage exists for each sum. There is no guarantee that a repair will write these preimages.

Even if independent phases were allowed, there is a related necessary test. At any interior position with two readings on either side, the sum of those two outer readings is $J^2$ times the present pair for an immediate cycle and $J$ times the present pair for a doubled cycle. Subtract $J^2$ times the present column of readings. Since $J+J^2=I$, the result is precisely its restriction to the slow set. That restriction must lie in $U$. The following counts use launch alignment.

Count the vectors of $U$ with nonzero pairs exactly on $s$, calling the count $h(s)$. For any assignment the number of compatible fully active vectors is $h(s)h(s^c)$ since the two restrictions have disjoint support. The [calculation](restricted.py) enumerates all $2^{16}$ attainable vectors. Each uniform choice allows 2,043 fully active vectors. Of the 4,094 mixed choices, 1,290 allow at least one. Each group needs at least four members and no mixed choice allows more than 99 vectors.

### What the actual repair permits

Use all sixteen [openings](TIMING.md#2b--solve-for-a-local-change) that double both instruments at 0 and keep both unchanged at 58 for every launch. Elsewhere only require the period-five instrument. This leaves 340 choices of slow set with 7,920 combinations of set and fully active launch reading. All $2^{80}$ launch products are in scope.

For each choice, stack into $E$ the differences between actual and required response rows through the tested position. A launch exists exactly when

$$
Ex=0,\qquad Mx=p
$$

is consistent. Every relation among these rows must vanish on the stacked right side. The [test](test_restricted.py) checks this by elimination, pairing openings related by reversing every sign. It also checks the rows by launching all eighty individual impulses in the calculation. For A, 920 combinations survive through position five. For every opening the count through position six is zero.

### 2b · A misleading agreement on settled books

We selected [one such launch](PLAN.md#2b--can-a-correlated-launch-imitate-a-shared-clock-conversion) by calculation. The three full settlements use the same launch, with fresh draws. Each patch sees just its first two pairs to choose the rate. The [receipt](restricted.json) lists that rate and the first missed position, with null for an unavailable rate or no miss in the book.

- A gives six immediate and six doubled clocks. All agree with their forecasts through position five. At six the patches at 1, 2, 10, 13, 21, 26 and 33 miss together. At eight another three miss. Only 0 and 58 last to the end.
- B gives incompatible starts at 2, 26 and 49 despite its agreement with A on every passive return to the sender.
- Plain keeps the immediate rate everywhere.

This excludes even selected launches for this seven-reading demand. It leaves open different event matches, inactive patches, other openings and clocks built from different measurements.

## Could another rotation-symmetric mask avoid the restriction?

Keep the same period-five dynamics and take any nonzero binary mask $v$ with $(L^2+L+I)v=0$ invariant under the five turns fixing its pentagon. Allow support on the entire sphere. Transport it by the proper rotations and pair it with $Lv$. For each of the 255 choices, require $NRML=0$ as a matrix. These are linear equations in just the twelve rate bits. In each case their rank is eleven.

| Rank of the transported pairs | Choices of initial mask | Free rate bits |
| ---: | ---: | ---: |
| 6 | 15 | 1 |
| 12 | 60 | 1 |
| 16 | 180 | 1 |

The following argument also explains the result. The only mask in this sector fixed by all rotations is zero. Indeed a fixed mask is constant on each of the two home orbits. The [test](test_overlap.py) intersects these masks with the polynomial kernel.

Suppose a mixed rate works. On the span of the masks the prescription $m\mapsto r_i Lm$ for each component at patch $i$ is linear and well defined. Every relation is respected since the right side paired with every launch obeys that relation. The operator $L$ is invertible here with inverse $L+I$. Composing with that inverse yields a projection selecting whole patches. Applying rotations to the projection gives projections for every rotated choice. They commute since on every spanning mask each acts by zero or one.

Group patches that receive identical choices under all these projections. Products of projections and their complements select each group separately. The groups are permuted transitively by the rotations. Each has size dividing twelve and at most six since there is more than one group. The five turns fixing one pentagon permute its group. On the other eleven pentagons they fix only its opposite and have two orbits of size five. Thus a group can be a singleton, an opposite pair or a set of six. The last case would give a nontrivial action of the rotation group on two groups. That is impossible since the rotations are generated by elements of odd order.

For singletons, sum all twelve first masks. The sum is rotation invariant and hence zero. Selecting one singleton would give a nonzero mask from zero. For pairs the same argument forces opposite first masks to coincide. Sum over the six pairs using one representative each. This sum is again invariant. Selecting one pair gives the same contradiction.

## Locality alone gives a sharper two-patch test

Compare the four masks $v,Lv,w,Lw$ at 0 with those at another centre. Require the two rates to differ on both clocks for every launch. Flip just one launch sign. If no change in a later reading can travel beyond a stated radius in one entry, the changed output column vanishes outside that radius. Restrict each mask to that neighbourhood. Any vanishing sum of the restrictions must give zero when added over the required changes.

For instance compare 0 with 1 and flip home 3. Within two contacts of 3 the four masks $v_0,w_0,v_1,w_1$ sum to zero. The requested changes sum to one. This test assumes only that the difference of the two output columns stays within reach. It permits arbitrary activity in the unchanged book.

The [local calculation](test_overlap.py) checks every launch address at the eleven other patches. At five patches eight addresses contradict a one-contact response, and two of those also contradict a two-contact response. At five others six addresses contradict a one-contact response. Only the opposite patch passes the one-contact test. This is why a successful pair of distant clocks gives no general clock conversion on this chart.

The implication for a search is specific. Preserve the shared readings when assigning local times. A rate inferred from a repeated whole field sample can fail even at the first event. A signal return and its processing delay give separate experimental questions that do not require a prescribed repetition at every patch.
