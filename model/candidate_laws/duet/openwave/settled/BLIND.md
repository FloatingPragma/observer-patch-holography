# Can a phase change a paid transfer?

22 December 2026 · 1 and 2a · Native Duet L0

**Yes for a phase within the triplet.** Two equally probable opening
records give different chances of the very next offered 2→3 transfer.
The initial hands, offered settings, loads, reserves, edge readings and
per-home ready counts agree. The two preparations differ in which
ready answers coincide. A central link phase alone cannot give this
effect.

[Check](blind.py) · [Record](blind.json). Run
`python -m model.candidate_laws.duet.openwave.settled.blind` from the repository root
with NumPy and mpmath available. These are calculated branch probabilities.
The calculation compares the native implementation to a 45-decimal
interval evaluation using [Duet's interval turns](../current.py).

## Two preparations from the ordinary opening

Start with a double at 1 and singles elsewhere. Use the ordinary hand
at every home, blank seams and price 19 throughout. Match the following
local lists, all load offers of choice 0. Each pair is in home order.
R adds one tick at that home. W is a wait.

| Pair | Joint hold | Split approvals |
|---|---|---|
| 0,1 | RR | WR |
| 0,1 | WW | RW |
| 1,2 | RR | RR |
| 2,3 | score transfer | score transfer |

Through the first three rows home 1 has two ticks and homes 0 and 2
have one apiece. The first approval in the left column leaves the
double at 1. The third row moves it to 2 in both columns. Through
arrival and before the question at 2 and 3, both columns give the same
static records at every step. In particular, 1 and 2 now have price
18.5 and the 1–2 reading is −1. A successful final transfer is a new
shared event on tick 2 at 2 and tick 1 at 3. It changes the 2–3 reading
to −1. The moving branch is funded.

For a free lottery, require the listed contacts and no other questions
at these homes through their respective last listed rows. Unrelated
offers outside the still-pending homes may be summed out. The indicators
for the specified settings have the same positive lottery weights in
both columns. The prefix probabilities below are conditional on those
settings. The records themselves are distinct. No answer is used to
set a later offer.

| Conditional probability | Joint hold | Split approvals |
|---|---:|---:|
| Listed answers through 1→2 | .00576921358 | .00576921358 |
| Home 2 ready on the next offer | .35330655528 | .35351015917 |
| Actual 2→3 move | .11984458630 | .11991365047 |

For a scheduled preparation through 1→2 followed by free offers,
score zero unless the next contact touching either 2
or 3 is the moving offer 2→3. With 3 untouched through the preparation,
the conditional lottery factor is $(13/1200)/(5/24)=13/250$. Five
edges and four faces touch this pair. Only one of the two load choices
can move this sign. The free scores are **.00623191849** and
**.00623550982**. The contact selection can be made on the local lists
by requiring the transfer question to be 2's second and 3's first.
For a **free opening** count complete matches to the four local lists,
with no intermediate test about when 3 was first touched. The remaining
homes with pending questions are 0123, 0123, 123, 23 in row order.
The total lottery factor is $(13/420)^2(13/335)(13/250)$. The absolute
probabilities per opening are $1.33667261$ and $1.33744291$ per billion.
The rarity limits a direct frequency assay.

The interval for split minus joint transfer probability lies inside
$(.00006906416,.00006906417)$. All work and phase answers at the
receiving single are summed out. The native replay checks the positive
work 3, phase 4 branch. Every possible receiving answer gives the same
future statistics on the untouched partner and traveller, since this
odd exchange factors after the swap.

## Why the comparison isolates a phase

Let $r,w$ denote the ready and wait amplitude filters at 19 and $u$
the ordinary opening. Put $V=U_1(+\pi/6)$ and $T=U_0(-\pi/6)$.
The port 1 turn commutes with both filters. In its triplet the port
projector $P_1$ lies in the score-one eigenspace of the hand.
The two score-one components have equal readiness. Thus $V$ adds
a relative phase to that ray while preserving all score populations.
Its doublet action is unitary within one score.

After two offers the sign at 1 has unnormalized hand $V w r u$ or
$w r u$. At 0 the alternative extra turn is $V^*$ and order of filters
can also be reversed. Both probabilities agree exactly. Home 0 is
outside the scored continuation. After the accepted transfer the sign
at 2 carries
$$
z_j=T r V^j w r u,\qquad j=1\text{ (joint) or }0\text{ (split)} .
$$
The prefix probability is $\|w r u\|^2\|z_j\|^2\|r u\|^2$.
The move probability on the next question is
$$
\|r u\|^2\frac{\|r_{18.5} z_j\|^2}{\|z_j\|^2}.
$$
The first expression is independent of $j$. The second distinguishes
the arms because $T$ mixes the triplet scores. Removing only the
$P_1$ phase in the joint hold makes these last rates equal. Doublet
rotations cannot affect either expression. The equal prefix and the
unequal accepted movement are the new comparison here. The ten-component
[carried-current result](../CARRIED_CURRENT.md)
already proves sensitivity to triplet coherence.

## Bound on what the result says

For arbitrary histories, [BACKREACTION](../BACKREACTION.md)
already proves invariance under a pure central phase change at fixed
classical rule, when phase labels 0 and 3 are pooled. An independent
forward check on the 25 matrix units for each parity verifies the
step involving the sharp instrument. Let $D$ remove coherences between
triplet and doublet and $M$ sum the two actual phase branches. Then
$$
D M(X)=M D(X)=(X_{00}+X_{33})(E_{00}+E_{33})/2 .
$$
This is an identity of linear maps, so holds with spectator systems.
All other single-home maps preserve the two blocks or read within them.
The swap just permutes the blocks by home, and both central gates
are scalar on the joint sectors. Applying $D$ independently at every
home after every coarse branch therefore gives the same unnormalized
dephased output under arbitrary central phases. Its trace is the
probability of the scored history. Induction also covers settings
chosen from earlier coarse records. The two fine outcomes separately
can distinguish phases. Selecting them, feeding them back or replacing
the analyser changes the test.

The file also checks a larger effect with **supplied** hands. Put
$u=e_0$ at the singles and $(u\pm i e^{i/16}v)/\sqrt2$ on the double,
where $v=(P_0u-2u/5)5/\sqrt6$. Begin directly at the 1→2 row.
The two 2→3 rates are .09763067 and .10066134. This stronger effect
depends on those supplied preparations. The ordinary opening experiment
above requires neither. Neither result identifies an electric force,
a distance or an autonomous field carrying a central phase.
