# Four readings select the entropy slope

**2a · Which records matter?** On the [15 registered homes](STRESS.md),
four signed reports determine whether contact 11 has two possible field
outcomes **with all other fields held fixed**. If it does, they select
the ratio of the two reference probabilities. This verdict concerns a
family of matched copies. It does not identify a particular hidden
history or say whether the stocks in one trial could move.

Use the [Level 202 v5 manifest](../../cloud/receipts/level202-r13952/manifest.json),
job `20261216-v5-r13952-02`, seed 2026120202, shot zero, SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The [common receiver check](README.md) identifies the homes. Take the
first incoming load and charge at each home, using label 1 for a
positive single. On fresh copies start all links at zero and apply the
[primary rule](../../SPEC.md#primary) on the sixteen mutually enrolled
contacts. Count from zero in catalogue depth and owner order. The index
names an appointment, without assigning a common elapsed time.

| Index | First home → second home | Rightward field in thirds |
|---|---|---|
| 4 | 790 → 1113 | 0 or +3 |
| 7 | 785 → 787 | 0 or +4 |
| 9 | 1106 → 1107 | 0 or +3 |
| 10 | 1118 (observer 0) → 1119 | 0 or +4 |
| 11 | 790 → 796 | 0 or −3 |

Add 1597150000 to the names. Read the field in the first home's
orientation. The partners use opposite signs. Hold out contact 11,
whose reading is $-3J$. Require $E_4=3$ and count zeros $z$ among
$E_7,E_9,E_{10}$. If the guard fails or $z=0$, the field word has no
partner. Otherwise the ratio of masses at $J=0$ and $J=1$ is
$(z+1)/z$. Only the three zero tests are needed given pairing.

## Exact replay and a control

The [enumeration](eligibility.py) gives 1,536 sharp alternatives. With
the collar and signed link fixed at each step the branch is unique.
For incoming loads $m,n$ each branch has probability $2^{-|m-n|}$.
Keep the field word and incoming and terminal loads, summing out the
private collars. This gives 1,150 public histories and 432 field words.
The weights below have denominator 16,384.

| Verdict | Pairs | Words without a partner | Mass at 0 | Mass at 1 |
|---|---:|---:|---:|---:|
| Unpaired | 0 | 236 | 12416 | 0 |
| 1 zero | 41 | 0 | 768 | 384 |
| 2 zeros | 43 | 0 | 1152 | 768 |
| 3 zeros | 14 | 0 | 512 | 384 |

For a transfer $dp$ of probability from word $x$ to its partner $y$
at the reference, the change of Shannon entropy to first order is
$\log(p_x/p_y)\,dp$ nats. Every pair in a row has the same ratio.
Thus the pooled change in $J=1$ mass within each paired row suffices
for arbitrary sums of those tangents. This uses the stated reference
weights. Omitting the guard and pooling all words with three zeros
gives $4992/384=13$ instead of $4/3$. The extra mass has no partner.

**Why four are necessary.** Start with $E_4=3$, $E_{15}=-3$ and all
other readings zero. The two masses are 32 and 24. Change only $E_4$
to zero and they become 56 and 0. Instead change only $E_7$ to 4,
$E_9$ to 3 or $E_{10}$ to 4. The three resulting pairs are (24,16),
(24,16) and (48,32). All five words occur at $J=0$. Any omitted
question therefore permits an indistinguishable word with a different
verdict. This proves uniqueness among fixed subsets of signed links
and the same worst-case minimum for adaptive link queries. The last
three changes also prove the minimum given pairing. This bound excludes
neither other instruments nor prior restrictions on preparations.

**2b · Limit.** The reports select a statistical slope. They supply
no independent proper-area or volume comparison. From the repository
root run the [checks](test_eligibility.py) with
`python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/openwave/world/test_eligibility.py`.
