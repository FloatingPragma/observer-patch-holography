# When do unchanged clocks see a payment?

The response is conditional on the [Joint instrument](../README.md). Duet supplies the quantum probabilities and measurement updates. The test below checks one consequence of retaining coherence.

**A packet carries more work inwards than outwards at four successive depths.** The contact counts locate the deposit and predict when the difference first appears between homes whose own rates stayed fixed. The same counts predict the personal rates in a separate experiment. This is Duet Joint on the complete level 0 sphere. The final law remains open.

[Plan](PLAN.md) · [Release](run.py) · [Arrivals](front.gz) · [Reader](read.py) · [Fresh clock plan](CLOCK_PLAN.md) · [Clock releases](clocks.py) · [Clock replies](clocks.gz) · [Checks](test_front.py)

## 1 · Substrate

Ten matched cancellations paid twenty reserve halves in each of six preparations. Home 5 collected and counted them as in the [release test](../release/README.md). It sent $D$ halves to one home and put the rest, $w$, in a packet. Keep the two amounts, the recipient and the entire accounting record from the reader. It gets neither their sum nor the placement of the original pairs.

Use the same rotations on the tree in every preparation to split one launch equally among the twenty odd idle slots. Start with no contact amplitude. Set every turn to zero. Collect one packet after five exchanges and check the extra offers its recipient can pay for. Compare the earlier arrivals on copies. The exchange number is an apparatus setting. No elapsed time or physical distance enters.

## 2a · Observer measurements and effective fields

### Locate the change and weigh the packet

The [Joint rule](../README.md) uses each upper hand's ready probability $p_i$. A deposit of $D$ halves at one home changes its rate from $p$ to $rp$ with $r=\exp(-D/64)$. Write $m=w/64$. The packet's odd reflection weight is $(p_i m/2)^2$. The weight on the contact towards $j$ is $a_{ij}=p_i q_{ij}/3$ with $q_{ij}=p_i p_j/(p_i+p_j)$. The choice of these weights sets the work scale.

After one exchange the probability arriving at $j$ from $i$ is $a_{ij}p_i^2m^2/20$. On an ordinary contact in either direction this is $K=p^4m^2/120$. Across a contact to the slower home it is $2rK/(1+r)$ going in and $2r^4K/(1+r)$ coming out. Thus three inward excesses locate the source and their direction ratio gives $r^3$ for outward over inward.

At an untouched contact sufficiently far away the second probability is $K[2-(pm)^2]^2$. Along with $K$ this fixes both positive unknowns. For the planned reading the [reader](read.py) first demands a unique site or a uniform pattern from the first reports alone. It pools second arrivals only between homes at least two links from the site. It checks all integers from 0 to 32 independently for $D$, $w$ and the ordinary upper price label $\ell$ in $p=\exp((\sqrt5-3)/32-\ell/64)$. The blank packet leaves every clock compatible. The priced packets all give $\ell=1$.

### Why the first change goes inwards

Normalize ordinary contact amplitudes by $\sqrt K$ for a paid packet. Without a source their common value $u_n$ satisfies

$$
u_0=0,\qquad u_1=1,\qquad
u_{n+1}=[2-(pm)^2]u_n-u_{n-1}.
$$

Indeed the normalized even part of the local reflection direction and the odd idle slot span a rotation plane for a uniform launch. Exchange keeps the first direction and reverses the second. The rotation has cosine $1-(pm)^2/2$. This gives the recurrence and the second probability above.

Let depth count links from the source. Between depths $d$ and $d+1$, for $1\le d\le4$, the two directed amplitudes equal $u_n$ through stop $d$. At $n=d+1$ they are $u_n$ inwards and $u_n+\delta_d$ outwards, where

$$
\delta_1=\frac{p^2}{3}\frac{2r}{1+r}(r^{3/2}-1),
\qquad \delta_d=h_d\frac{p^2}{3}\delta_{d-1}\quad(d>1).
$$

The numbers $h_d$ of neighbours one link closer are $1,1,1,2$ across the four layers. The [checks](test_front.py) cover all possible source locations.

To see the first step, write $v$ for the positive reflection direction at an ordinary neighbour of the source. The first incoming contact amplitudes there are proportional to $v_j$ with common factor $pm/\sqrt{20}$, except that the source input has an additional factor $r^{3/2}$. The even idle amplitude has the same common factor times its component of $v$. The odd amplitude depends only on $p$ and $m$. In their scalar product with $v$ the sum of the squared nonodd components stays fixed. Only the source input contributes a change, proportional to $a_{i,\mathrm{source}}(r^{3/2}-1)$. Reflecting doubles it. This gives $\delta_1$ on each outward contact.

At the next layer only the closer neighbours can have supplied a change by the first possible stop. The direct subtraction in the reflection acts on the still unchanged outward slot. Each changed input contributes twice the product of two ordinary contact components, $2p^2/6$. Induction proves the formula. The inward slot at this stop came from a home one link farther away.

For $0<m\le1/2$ and $0<p\le1$ the recurrence coefficient is between $7/4$ and 2. The first five values starting with $u_1$ are at least one, by substitution in the polynomials $1,z,z^2-1,z^3-2z,z^4-3z^2+1$ on this interval. When $0<r<1$, $-1/3<\delta_d<0$. Squaring therefore gives a strictly larger inward probability. The packet carries the same credit at any exit, so multiplying by $w$ also gives the direction of the expected transfer of work.

## 2b · Shared readings

Every home receives the twenty books. The four split payments give the following readings. The last column is a second calculation described below.

| Home found | Deposit | Predicted packet | Extra halves paid out | Remote interval in halves |
| ---: | ---: | ---: | ---: | ---: |
| 7 | 4 | 16 | 16 | 15.16 to 16.81 |
| 16 | 8 | 12 | 12 | 11.63 to 12.55 |
| 8 | 12 | 8 | 8 | 7.65 to 8.30 |
| 17 | 16 | 4 | 4 | 3.68 to 4.20 |

The uniform control gave a payment of 20. The zero packet gave zero and no location. Both withdrawals agreed. With a deposit and a paid packet, all 112 pooled directional proportions through onset include their predictions. Earlier comparisons include calibration data. The **32 proportions at onset** use no fitting counts. In all 16 comparisons the inward interval lies above the outward one. No earlier pair of intervals separates. For example, with eight deposited at 16 the three outer contacts at stop five gave 985827265 inward and 984507858 outward arrivals. A rule changing only the price of leaving the source and keeping all later remote currents balanced fails this comparison.

### A second reading without a price grid

This calculation followed the planned test. Use three inward excesses to locate the home. Divide each pooled probability at onset by its number of contacts. Let $B_d$ be the square root of the resulting inward probability minus the square root of the outward probability. The sign bounds above give $B_d=-\sqrt K\,\delta_d$. Consequently

$$
p^2=3B_2/B_1,\qquad w=64\sqrt{120K}/p^2 .
$$

Estimate $K$ from the first ordinary arrivals. This uses no numerical value for the clock, the deposit or the allowed payments. The table gives continuous bounds before rounding to whole halves. The units still come from Joint's own calibration. Both calculations reuse the same arrivals.

For each stop the full distribution determines multinomial counts with the resolution of $2^{36}$ independent readings on an unchanged preparation. There are six prepared spheres and one actual collection each. The large count is a chosen detector precision. Exact binomial intervals use tail $0.01/2000$. Per preparation, 60 first directions, one pooled second reading, 28 pooled comparisons and one pooled first reading fit inside the budget of 1000 proportions across the six releases. The bounds apply simultaneously to the true location's pools and the individual directions used to select it. Price ties remain ties.

### What distinguishes a clock from a direction of motion?

The slower home releases less into **all** its ports. Conditional on leaving one particular ordinary neighbour on the first exchange, the port to the slower home actually has smaller weight than either ordinary port, by the factor $2r/(1+r)$. The inward current compares two directions across a contact. It does not show that an individual sign falls towards the deposit. A wave on this material network accounts for the complete effect. Independent ranging, a shared proper time and an inertial mass for a stable species remain open.

### Which home sent the packet?

A further control tests the memory during the launch. Suppose a pointer keeps perfectly distinguishable records of the twenty origin homes immediately after splitting. The later detector ignores that pointer. The first arrival probabilities stay unchanged and the packet still funds the same extra offers on collection. At one exchange the incoming slot specifies the launch home. At two exchanges different launch homes can feed the same slot.

Use only contacts with both ends at depth at least two, or all contacts in the uniform control. Let $K$ and $H$ be the first and second probabilities per direction there. Write $a=p^2/6$, $b=(pm/2)^2$ and let $O=(1-2b)^2/20$ be the first probability of the odd idle slot per ordinary home. Without the record the recurrence gives $H/K=80 O$.

With the record, three distinct origins contribute the three incident contact inputs to the second reflection. Their squared coefficients sum to $(2a-1)^2+8a^2$. Both idle inputs still come from the same home. Their joint coefficient in units of $\sqrt K$ is $2(1-3a-b)+(1-2b)$. Thus

$$
H_{\rm recorded}/K=1-4a+12a^2+(3-6a-4b)^2\ \ge\ 2/3+80O .
$$

Indeed $a\le1/6$ and the first three terms have minimum $2/3$. In a mixture that keeps this record on fraction $f$ of releases, $f\le 3(H/K-80O)/2$. The [reader](read.py) uses the recorded fractions for all three quantities. In every paid preparation the residual interval contains zero and the upper limit on $f$ is below 0.0045. The three extra bounds per preparation fit in the same budget of 1000. This retrospective test uses the same data. The [check](test_front.py) also propagates each of the twenty individual origin launches separately and adds their probabilities.

The control excludes this specific loss of coherence within the assumed instrument. It leaves intact a classical wave with the same interference, an unused pointer coupled only after arrival, and other memory updates. The calculation does not establish equivalence or additivity on the full effect space required by [the operational Born theorem](../../../../../../Lean/EventAlgebra/OperationalBornBridge.lean).

### Fresh personal clocks

In the [follow-up](CLOCK_PLAN.md) repeat all six preparations independently with the same assigned locations and payments. Ask each face 4096 questions after the debit. Every home keeps all 12288 personal answers on its three faces including partner waits. The five nonzero packets predicted all 100 personal rates within the exact binomial intervals. Using the ordinary rate everywhere misses the four changed homes. In each of those four preparations the changed home has a lower interval than every other home. We made no prediction for the zero packet. All six fresh withdrawals agree. The tail per side is 0.01/240 across all 120 rates.

On [twenty different personal clocks](LATE.md) the funded home also has a lasting excess in its chance of collecting the packet. The limiting mean can be calculated from a six by six matrix.

### Replay

The OPH Python extension ran from the [Collider checkout](https://github.com/muellerberndt/large-defect-collider/tree/b07fd7d1359da63afd2a4ce163e7583ede3d5e72). The two decompressed SHA-256 values on both Windows and Linux are `3a2ee36f73081b32c6da05141e0c6c8d8787aaebdc65845888fb4a8a35e0c1ac` for the slot counts and `616f9ee47d57c08ff3d5ec58cf4966589a22dd50d7d5df0c690d0c8904fd7a0b` for the fresh clocks.

~~~sh
python -B -m model.candidate_laws.duet.experiments.duet_joint.front.run
python -B -m model.candidate_laws.duet.experiments.duet_joint.front.clocks 6
python -B -m model.candidate_laws.duet.experiments.duet_joint.front.read
python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/duet/experiments/duet_joint/front
~~~
