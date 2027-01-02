# Can slow changes in the sources fake a relay violation?

**2a · A finite test for [PC-011629](https://openrsi.foundation/openrsi-physics/commons/p/PC-011629/).** Yes, if the laboratories pair attempts in order. A classical example reproduces even the perfect four-setting table. With **hidden uniform random pairing** there is a finite test against classical responses with arbitrary local memory. It counts every relay failure. It needs no rate calibration between the three laboratory clocks.

## Why an order match can fail

Use the [four-setting experiment](FOUR.md). Alice and Charlie have four settings each, written $x,z=(1,\pm1,\pm1)$, and record signs $A,C$. Bob returns a sign triple $b$ or a failure. Use either all eight labels or the four Bell labels with product $-1$.

Suppose both sources cycle deterministically through coordinates $1,2,3$ in order of emission. In each slot they independently send fair signs to their respective wings and to Bob. Each wing multiplies its sign by the indicated coordinate of its setting. If Bob pairs by rank, the two coordinates always agree. He chooses uniformly among labels whose entry there is the product of the signs. For a uniformly sampled slot from a whole number of cycles this gives [the shared-coordinate construction](SETTINGS.md) exactly. Independent erasure at Bob and a local random sign flip reproduce every success rate and visibility. The source variables are independent at each fixed rank. Pooling the ranks has introduced a shared variable.

## What the observers must do

* Before the batch, fix its size $n$, the scoring rule, the error allowance $\epsilon>0$ and the local identifiers of $n$ attempts on each side. Each wing records the choice and sign against its own identifier, in its own local order. Assign a fixed sign to a missing outer detection. Keep the slot. Commit each recorded sign before the next local choice.
* Bob uses an independent, uniformly random permutation $\pi$ to pair his two sets of incoming systems. Slot $j$ on Alice's side goes with $\pi(j)$ on Charlie's. Bob performs the measurement on the **assigned** pair and records the two identifiers with his answer. An absent answer is a failure. Pairing after measuring other pairs would change the experiment.
* Keep the entire assignment hidden from the wings until their books are fixed. At every local slot use fresh independent uniform settings, independent also of the permutation and all prior device randomness. Isolate the three laboratories for the batch. In particular there must be no information about the settings at the relay, about the opposite settings at either wing, or about the pairing at either wing, even through timing. Compare books afterwards. Verify a bijection, including unsuccessful attempts.

For the quantum prediction, permuting the incoming systems of the second source at Bob permits exactly the measurement in [the construction](SETTINGS.md) on each new pair of independently prepared entangled pairs. Storage, switching, setting independence, separation and efficiencies are physical premises. A permutation of archived reports alone cannot provide them.

**Classical hypothesis tested.** All device randomness may be sampled in advance in one variable independent of the settings and permutation. Even shared randomness is allowed. Given it, each wing may use the slot, its own past choices and outcomes, and its current setting. Bob may use the variable and the entire permutation to decide every label and failure. This permits coordinated drift and memory. Bob cannot inspect the lists of responses actually reached by adaptive wings. For instance the next list could encode the preceding setting in its choice of column. Likewise, disclosing just the matched coordinate from Alice's cycle lets Charlie imitate that cycle under any permutation. A rejection tests this protocol. It does not certify source independence.

## The test from the three books

On success set $Y_i=b_i AC x_i z_i$ for $i=1,2,3$ and $Y_4=Y_1Y_2Y_3$. On failure set all four scores to zero. Write $\widehat H_i$ for their averages over **all** $n$ attempts, $\widehat\eta$ for the successful fraction and $\widehat L$ for the average of $Y_1+Y_2+Y_3-Y_4$. Use actual counts, without dividing by the number of occurrences of each setting.

Take any $r\ge0$ satisfying

```math
r^2\le\min_{1\le i\le3} \widehat H_i-2\epsilon,\qquad
 3r^2\le\widehat L-4\epsilon .
```

If there is none, the test is inconclusive. Reject the classical hypothesis if **any** of the following holds for such an $r$.

* $\widehat\eta<3r^2$.
* $r>\sqrt2-1$.
* $1/3\le r\le\sqrt2-1$ and $\widehat\eta<F(r)$ with $F$ from [the exact boundary](FOUR.md#exact-boundary).

The chance of a false rejection is at most $9\exp(-n\epsilon^2/2)$. The bound is simultaneous in $r$, so the choice of $r$ may use the counts. The batch size and allowance are fixed before seeing the counts.

## Proof

We use the following elementary bound. A conditionally centered increment $D$ with predictable range width $w$ satisfies $\mathbb E[\exp(tD-t^2w^2/8)\mid\text{past}]\le1$. Indeed the second derivative of the log moment generating function is a tilted variance, at most $w^2/4$ by measuring from the midpoint. Integrate twice at zero. The exponential bound iterates over a sequence of such increments.

### Replacing the independent settings

Fix the devices' randomness and the permutation, hence all of Bob's reports. For one matched pair, freeze the histories on both wings just before their respective choices. Write $f(x,z)$ for one of the four scores $Y_1,Y_2,Y_3,(Y_1+Y_2+Y_3-Y_4)/2$ as a function of the two fresh settings. Put $R(x)=\mathbb E_z f(x,z)$, $C(z)=\mathbb E_x f(x,z)$ and $\mu=\mathbb E_{x,z} f(x,z)$ using uniform averages. These are functions of the two histories. Decompose $f-\mu$ into

```math
D_X=(f-C+R-\mu)/2,\qquad D_Z=(f-R+C-\mu)/2.
```

Conditional on Charlie's whole setting sequence, reveal Alice's choices in Alice's local order. Her past determines her current response list. Charlie's list and current choice are already fixed. Thus $D_X$ has conditional mean zero. Exchanging wings gives the same statement for $D_Z$ in Charlie's local order. These orders need not agree.

For a success the two conditional range widths obey $w_X^2+w_Z^2\le9/2$ on every realized pair.

* For $Y_i$ the table factors as the product of two sign lists. If one is constant, one width vanishes and the other is at most two. Otherwise each list has absolute mean at most $1/2$. The oscillation of either average $R,C$ is at most one and each width is at most $3/2$.
* For the last score the table is a sign matrix with orthogonal rows. Indeed $f=AC(\sum_{i=1}^3 b_i x_i z_i-b_4 x_4 z_4)/2$ with fourth columns and label as in [the four comparisons](FOUR.md). Each entry is a sign. The four setting columns form a Hadamard matrix on each side, so multiplication gives $ff^T=4I$. Row means have squared sum one and are multiples of $1/2$. Thus either one has magnitude one with the others zero, or all have magnitude $1/2$. The same holds for columns. Each width is again at most $3/2$.

On failure both widths vanish. Write $S_X,S_Z$ for the two sums and $V_X,V_Z$ for their sums of squared widths. The increment bound gives $\mathbb E\exp(2tS_X-t^2 V_X/2)\le1$ and likewise for $Z$, after removing the conditioning on the opposite sequence. Cauchy–Schwarz on the square roots and $V_X+V_Z\le9n/2$ give

```math
\mathbb E\exp(t(S_X+S_Z))\le\exp(9nt^2/8).
```

Hence by exponential Markov with $t=2\epsilon/3$ the observed average exceeds the average of the frozen-history means $\mu$ by more than $3\epsilon/2$ with probability at most $\exp(-n\epsilon^2/2)$. Apply this four times. For the unscaled $\widehat L$ the penalty is $3\epsilon$.

### Replacing the pairing

Now fix the devices' randomness and both complete setting sequences. This fixes both arrays of response lists, including the data-dependent lists, independently of the permutation. Bob's labels can change with the permutation. Use upper bounds that hold **for every** choice of these labels.

Write $a_i,c_i$ for the four Walsh coefficients of the two lists on a pair. Each list is pure of type $i$ or mixed as in [the classification](FOUR.md#why-a-classical-relay-has-a-limit). Let $J$ indicate a pure match and $M$ indicate at least one mixed list. Use five functions of a proposed pair, all in $[0,1]$,

```math
|a_1c_1|,\quad |a_2c_2|,\quad |a_3c_3|,\quad J,\quad J+M/2 .
```

The first three bound the three frozen-history means. The unscaled fourth score combination has frozen-history mean at most both $(1_{\rm success}+J)/2$ and $J+M/2$, by the same classification.

For any of the five functions, the expected average under random pairing equals the average over all cross pairs. Reveal partners successively. Completions for two choices of the next partner correspond by swapping the two assigned partners. This changes an average by at most $2/n$. For the first three functions it changes it by at most $1/n$, since the numerator change in a product factors as a product of two differences in $[-1,1]$. Thus the successive conditional expectations have increments of at most these range widths. The exponential bound gives an upper tail at most $\exp(-n\epsilon^2/2)$ for deviations $\epsilon/2$ on each product and $\epsilon$ on the last two functions.

### Applying the exact boundary

Let $p_i,q_i,h,k$ be the empirical proportions of pure and mixed lists on the two sides. Set $W=\sum_{i=1}^4 p_iq_i$. The five cross-pair averages are $(p_i+h/2)(q_i+k/2)$ for $i=1,2,3$, then $W$ and $W+(h+k-hk)/2$. Outside the nine exceptional events,

```math
\widehat H_i-2\epsilon\le(p_i+h/2)(q_i+k/2),\quad
 \widehat L-4\epsilon\le\min\lbrace (\widehat\eta+W)/2,\ W+(h+k-hk)/2\rbrace .
```

The actual success fraction appears because the bound with $J$ counts the realized successes. No estimate of an underlying success probability is needed. In particular the second expression in the minimum is at most one. Also the frozen unscaled combination is at most one per success and zero otherwise, giving $\widehat L-3\epsilon\le\widehat\eta$. The [necessary inequalities](FOUR.md#eliminating-the-source-probabilities) now apply to these empirical proportions. The union bound proves the claim without any independence assumption between the nine events.

## Example with invented counts

Use four Bell labels, $n=1536000$ and $\epsilon=3/1000$. For each choice of settings and outer signs enter 12,000 failures. For each such choice and each label enter

```math
200\left(15+4AC\sum_{i=1}^3 b_i x_i z_i\right)
```

successes. These are the exact expected counts at success rate $1/2$ and visibility $4/5$. They give $\widehat H_1=\widehat H_2=\widehat H_3=2/15$, $\widehat H_4=0$ and $\widehat L=2/5$. Taking $r=89/250$ gives $F(r)>0.5207>1/2$. The test rejects, with false rejection probability under the stated protocol bounded by $9\exp(-6.912)<0.009$. This example tests the arithmetic. It gives no guarantee about power and contains no laboratory data.

Run `python3 -IBS matching.py` here. The [replay](matching.py) checks both label alphabets, the memory bounds, the swap argument, the invented counts and controls. Counts cannot check timing isolation or assignment integrity. Those need independent records. There is no physical trial or reference-law realization here.
