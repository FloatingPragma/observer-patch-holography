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
