# Can the two directed readings be one coherent step?

**There is a missing joint reading.** On a new pair of probes the proposed step predicts .7789 when both neighbours ask on port 5. Once three other joint distributions are fixed, independent local replies with arbitrary shared memory can give at most .5056. Across all native settings the exact cost of simulating the target by a mixture of local and unrestricted trials is **17.89 percent unrestricted trials**.

[Exact certificate](joint_step.py) · [Matrix and assignment checks](test_joint_step.py) · [Measured directed comparisons](CONTACT.md)

This calculation tests an extension of experimental Janus Balance for OPH-04 and OPH-05. Janus remains the reference candidate and the final law is unknown. The results are predictions and exclusions for the specified interface. No new joint reading is attributed to the settled books.

## 1 · What is allowed to cross

Fix the public prefix and positive parity of one [matched contact](RING.md) at position one. Both homes prepare port 1 afresh. Each independently chooses a native question after the hypothesized step. Use one representative from each opposing pair, in order $0,1,7,10,11,5$. Compare the two sign products as binary answers. Opposite questions simply reverse the sign.

On a local trial allow arbitrary communication and shared randomness **before** the settings, with a distribution independent of the settings. Afterwards each reply can use only its own setting and retained data. All private random choices can be sampled in advance. Thus a local trial is a mixture of deterministic assignments of six signs per side. The [four-home control](FOUR.md) allowed a sequence of measurements during the probe and therefore need not obey this constraint.

On unrestricted trials allow even a message carrying a setting. Decide which trials are unrestricted independently of the settings. This is the [local content question](https://arxiv.org/abs/0909.3839) for a finite set of comparisons. It bounds a simulation resource. It gives no physical frequency of actual signalling events.

## 2a · The fourth setting pair

Apply the [same change of question](CONTACT.md#2a--what-the-modular-step-would-do) to both factors together. Use $Z$ on port 0 and write $U=\exp(-i\pi Z\otimes Z/5)$. For questions $A,B$ the hypothesis for their joint product is $U(A\otimes B)U^*$. Earlier measurements implemented a controlled question after an axial reading. Extending this to all products on two fresh inputs is an additional premise.

Take $g=1/\sqrt5$. With $X$ along the transverse part of port 1, each probe has coordinates $(2g,0,g)$. Write $E_{ab}$ for the expected product at ports $a,b$. Multiplication of the Pauli matrices gives

$$
E_{00}=1/5,\quad E_{05}=E_{50}=g+2/5,\quad
E_{55}=(3+2g)/5,\quad E_{07}=-3/5,\quad E_{57}=(2-3g)/5 .
$$

The individual means are $g$ on port 0 and $3/5$ on port 5. The [checks](test_joint_step.py) compare every one of the 144 joint probabilities from the real coordinate calculation against complex matrix conjugation.

Suppose the first three distributions, at 00, 05 and 50, are fixed. Let $A_0,B_0,A_5,B_5$ be the four replies of a local assignment. The facts about 05 and 50 have a simple description. When the partner's axial sign is positive, the rotated question on 5 lands on port 1, giving a certain positive answer. Thus $A_5=-1$ requires $B_0=-1$, and $B_5=-1$ requires $A_0=-1$. Both negatives on 5 can occur at most as often as both negatives on 0, with probability $(1-g)^2/4$. Each negative on 5 has probability $1/5$. Hence

$$
E_{55}\le1-4/5+(1-g)^2=7/5-2g .
$$

This is sharp. Draw the independent axial signs with mean $g$. If both are negative, set both later signs negative. If exactly one axial sign is negative, let the other side's later sign be negative with probability $(\sqrt5-1)/2$. All remaining signs are positive. This matches all three specified distributions exactly.

For uncertain readings one may instead use $-E_{00}+E_{05}+E_{50}+E_{55}\le2$, which holds for each deterministic assignment. The target exceeds it by $(12g-4)/5$. Uncertainties in all four terms must enter the comparison.

## 2b · A sharp bound over every native setting

Another four setting pairs give a larger gap. On any local trial,

$$
-A_0 B_7 + A_0 B_5 + A_5 B_7 + A_5 B_5 \le 2 ,
$$

since exactly one of $B_5-B_7$ and $B_5+B_7$ is nonzero. An unrestricted trial contributes at most four. The proposed table has mean $2+4g/5$. Thus the unrestricted fraction must be at least $2g/5$. If a measured score differs from the target by at most $\delta$, the lower bound becomes $\max(0,2g/5-\delta/2)$.

**Attainment.** The [certificate](joint_step.py) lists 31 assignments. The high six bits of each word give the left answers, the low six the right. Within each half start at the most significant bit and use the stated port order, with a set bit meaning a negative answer. A row $(w,a,b)$ has unconditional mass $(a+b\sqrt5)/200$. These assignments were found by maximizing local mass under the 144 probability bounds, then solving the tight linear equations exactly. No optimizer is needed for verification.

Subtract the listed weights from their respective outcomes. For each of the 36 setting pairs the exact remainder is nonnegative, has mass $2g/5$ and has fair marginals after normalization. The algebraic checks verify each of those statements. The remainder can therefore be realized by having the left home share a fair sign with the right and report its setting. The left answers with the sign. The right agrees with probability equal to the normalized total mass of the two equal outcomes for those settings. This realizes the complete answer table. No minimum on the size of that message is asserted.

**The setting report would remain in the receiving home’s journal.** Matching just the two final answers in this way would not give operational independence for their full records. The unrestricted construction is a control. If even one setting can affect a remote answer before the choice is recorded, or the choice is correlated with the preparation, the local comparison needs a different causal analysis. No timing order of the repair is interpreted here as a physical separation.

For the next repair this gives a concrete test. Hold the three axial distributions fixed and predict the two port-5 replies when neither home has received the other's setting. Check the entire history available at each decision, including absences and eligibility. Any ordinary shared reset followed by independent response functions fails the coherent prediction, even when its one-direction changes work perfectly.

~~~sh
python -B -m model.candidate_laws.janus_balance.joint_step
python -B -m pytest -q -W error --confcutdir=model/candidate_laws model/candidate_laws/janus_balance/test_joint_step.py
~~~
