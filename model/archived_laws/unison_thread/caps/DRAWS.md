# Why do two runs have the same active answers?

**2a · 2b.** A held Thread history has just 23 binary answers
during repair. On the [remote probe](REMOTE_PLAN.md), 13 pairs
of runs on the same settings match on all 23. Each pair differs
at the seal on 15 to 28 homes. These are legitimate repeated
measurements. Removing matches would select on the outcomes.

[Independent audit](draws.py) · [Numbers](draws.json) ·
[Probe manifest](probe.json) · [Grid plan](GRID_PLAN.md)

## What was checked

The counted reading is home 0's sign on active write 21. Each
origin uses $\pi/(6\log 3)$ per active write. Homes 0 and 79
check the same measurement through their own deliveries. The
probe manifest lists receiver 0 a second time as the origin of
the reading. Each trial contributes one answer.

The audit checks the full version files against the manifest,
rebuilds journal commitments and verifies both sealed deliveries.
The probe uses the actual shared meter tape from the original
settlement for each setting. The grid uses the **saved pass of
each grid setting**, including its observed pulse pair. Neither
uses substituted ideal settings.

For each fixed setting a separate detector calculation uses the
received contact words, visits and opening differences. It
exponentiates the hand generator, visits each available pair,
uses the [Taylor link update](../../unison_loom/reader.py) and
computes the sign probabilities. A changed final single resets
the hand after the read regardless of its sign. The rule makes
no further contact during delivery. Each home reads its final
sign one write past the last receipt, given by the greatest
enrolled hop count from that home. This gives 80 further answers.
The audit compares the calculated release probability with the
locked forecast before checking the draws.

The audit reconstructs each stream tag from the plan, checks
its correspondence to the runner and compares generator initial
states. It then regenerates every active and seal draw, matching
signs to the full archive in write and home order. Private draws
enter only this replay check. Distinct tags and matching draws
support correct execution of the specified pseudorandom protocol.
The statistical calculation assumes independent draws.

## Chance matches

At fixed settings the free turn, contact gates, read mask and
resets are outcome independent. Let $p_j$ be the predicted
positive probability of active sign $j$. For $m=2,3$, the
probability that $m$ trials agree throughout repair is

$$
 c_m=\prod_{j=1}^{23}\left(p_j^m+(1-p_j)^m\right).
$$

Among $n$ trials the number of matching pairs has mean
$\binom n2 c_2$. Disjoint pairs are independent. Two distinct
pairs sharing a trial agree together exactly when three trials
agree. There are three such pairings on each triple, each
occurring twice in the variance sum. This gives variance

$$
 \binom n2 c_2(1-c_2)+6\binom n3(c_3-c_2^2).
$$

Sum the means and variances over settings within each panel.
The check describes how often chance agreement should occur.
It supplies no independent calibration of the instrument.

On the 1,024 probe trials the predicted count is 14.24 with
standard deviation 4.21. There are 998 singleton active records
and 13 matched pairs, giving a lower tail of 0.4573.
Within each matching pair the full files
differ only in the terminal entries of `hand` and the same homes'
`local_root` values. In eight pairs both reported receivers even
agree at the seal. All 105,472 recorded signs replay exactly.
The 16 settings share eight held backgrounds. Repetition
supplies instrument trials conditional on those settings.
No one observer receives all those histories.

The [grid](trials.json) uses 50 settings on one held background.
All 164,800 answers from 1,600 trials agree with their assigned
draws. There are 1,594 singletons and three matched pairs. In
each pair 20 or 21 terminal answers differ. The model predicts
12.38 pairs with standard deviation 3.67. **Three or fewer is
unusual** under these assumptions, with a lower tail of 0.002081.
This diagnostic and its direction were chosen after inspecting
the matches. It has no preassigned error budget. The replay
shows how those particular pseudorandom draws produced the count.
It cannot establish statistical independence as a theorem.

### Where the shortage occurs

Omit **only** the release at 0 on 21 from each active record in
the grid. Even then the other 22 signs already leave just five
matching pairs. Each occurs in a different setting. Conditional
on those other answers and the independent instrument model,
restoring the release preserves a pair with probability
$p^2+(1-p)^2$ for that setting. The five independent probabilities
are 0.5122, 0.5706, 0.7741, 0.6653 and 0.7951. Convolution gives
probability 0.5503 of at most three surviving pairs. The shortage
is evident before looking at the sign used in the clock test.
This check uses all 1,600 runs and does not erase the unusual
unconditional count.

## How the tail is calculated

Let $w$ range over the probabilities of complete 23-sign
transcripts within one setting. Put

$$
 A(x,z)=\sum_{k=0}^n x^k z^{\binom{k}{2}}/k!,\qquad
 B(x,z)=\prod_w A(wx,z).
$$

Use one factor per transcript, even for equal probabilities.
Having $k$ copies of one transcript contributes $\binom{k}2$
matching pairs. By the multinomial rule the probability of
$m$ pairs is $n![x^nz^m]B$. To avoid listing the transcripts,
compute $D=xA'/A$ by coefficient division in $x$. The coefficient
of $x^k$ in $xB'/B$ is the corresponding coefficient of $D$
times $c_k=\sum_w w^k$ from the product formula above. This
determines $B$ recursively from $B(0,z)=1$. Truncating in $z$
at the observed pair count retains every term of the lower tail.
Multiply the resulting distributions over settings and sum
through the observed count. These finite identities are exact.
The reader evaluates them in floating point.

## Replay

From the repository root use the [Thread environment](../REPLAY.md).
With the two complete archives at `$work/probe` and `$work/grid`,
the last command suffices. To regenerate them, start with
a fresh working directory and use the pinned Collider checkout.

~~~sh
p=model.candidate_laws.unison_thread.caps
work=$(mktemp -d)
python -m "$p.probe" run ../large-defect-collider "$work/probe"
python -m "$p.grid" run ../large-defect-collider "$work/grid"
python -m "$p.draws" "$work"
~~~

Pass `probe` or `grid` after the archive parent directory for
a single panel. The joint check also rejects shared generator
initializations across panels. The manifests identify the trials.
Full verification requires the version archives. The `pairs`
rows in [draws.json](draws.json) list the setting, trial numbers,
number of homes with differing seal answers and which of 0 and
79 differ. The numerical margins and forecast deviations describe
the separate floating point replay.
