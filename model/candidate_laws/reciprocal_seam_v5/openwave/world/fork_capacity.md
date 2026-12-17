# One more exterior bit changes the capacity test

**2a · Records.** Use the [strict fork](FORK.md) with the same
[archived registration](fork_archive.json) and guarded fresh copies.
C (1600534731) and D (1600534782) keep their [primary trits](fork_consent.md).
C adds one answer at its **first continuing AC visit** after EA and AB.
Does it hold the neutral single? No intermediate position is read.
The [test](test_fork_capacity.py) uses the native release and both
collar outcomes. The extended frequencies are simulated.

Let $a,b,c,d$ be positive placement probabilities, $x=b+d$.
For D's answers outside, B, D, respectively, C's primary trit has
**2, 1, 1** possible completions. Including C's extra bit changes
these counts to **4, 2, 1**. Only the disclosed answers count.

| Placement | A | B | C | D |
|---|---:|---:|---:|---:|
| Probability of C's extra yes | .125075 | .249925 | .500075 | 0 |

Use the [first escape probability](fork_action.json) $p=.4996980763$.
From A the charge must stay at E, then the neutral must stay at A and
cross AC, giving $(1-p)/4$. From B add $p^2/2$ for two charge hops
followed by a neutral hop. From C the neutral stays with probability
½ unless the charge reaches A and stays there, giving
$1/2+p(1-p)(1/2-p)$. From D the AB encounter is already over when
the neutral can first leave D. This last zero is causal.

The expected log count rises from $(1-x)\ln2$ to
$[2(1-x)+b]\ln2$. At equal placements the increase is **¾ bit**.
The added conditional Shannon entropy is smaller. Given both primary
trits the placement is known, so the increase is the weighted mean
of binary entropies of the table entries, **.40807911 nats** at equal
placements. Both increases exceed half a bit.

**2b · A falsifier for unchanged accounting.** A sufficient area
premise on the same fixed-volume region would bound the expected
exterior log count plus an independently fixed background by
$\eta A$, with equality at the fair reference on a two-sided family.
The first derivatives would then agree. Test
$(a,b,c,d)=(1/4,1/4+t,1/4,1/4-t)$. At $t=0$ D's entropy and the
primary exterior count have zero slope. The enlarged count has slope
$\ln2$ and the added conditional entropy has slope $h(.24992456\ldots)$.
No constant background correction absorbs either change. At
$t=\pm1/8$ D's two entropies agree exactly while the enlarged counts
differ by a quarter bit.

Thus a budget saturated for the primary cannot silently include this
later record at the same area and background. Even half a bit of spare
capacity would be insufficient at the reference. The later contact
may belong to a different physical region or require separate accounting.
This control leaves the restricted primary identity intact and
determines neither proper area nor its response.

Run `python -B -W error -m pytest -q -p no:cacheprovider --pyargs model.candidate_laws.reciprocal_seam_v5.openwave.world.test_fork_capacity` from the repository root.
