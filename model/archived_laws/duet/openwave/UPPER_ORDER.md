# Which order of upper-doublet turns matters at fixed price?

**2a · Two native holding words give the same clock and work
probabilities, yet a later strict tag distinguishes them.** At
5, keep an upper-doublet sign in place while it accepts holds with
1 and 15. Reverse their order. Both turns leave the charges,
reserve and edge readings unchanged. On the subsequent 5–19
strict comparison observer 19 reads phase tag 4 with different
probabilities. This is a comparison of noncommuting internal
turns on a fixed placement.

[Executable](upper_order.py) · [Receipt](upper_order.json).
Run `python -B -m model.candidate_laws.duet.openwave.upper_order`
from the repository root. These are native branch probabilities
with a separately specified opening. No draws from the 5–19
archives are used to establish this contrast.

## The preparation and shared questions

Use the ordinary L0 board. Put a sign $s$ at 5 and its opposite at
19, all other loads single, all hands in the supplied $e_3$ ray
and all signed edges blank. Give 1, 5 and 15 reserve 3.5 and all
other homes 3. These three supplied spare halves distinguish this
preparation from the [settled two-half experiments](row_04/README.md)
at the reserve floor. They permit both alternatives of either
odd comparison to pass the affordability guard.

Compare two matched histories. The first is an accepted hold on
5–1 followed by an accepted hold on 5–15. The second reverses
those two contacts. In both cases use the holding sign of the
native fair setting and require both participants to answer ready.
The selected sign remains at 5, and 1 and 15 remain singles.
Next take the 5–19 strict comparison, testing each setting
separately, with both participants ready. Keep all work and phase
outcomes. All contacts are the next local questions of the relevant
pending participants through their last stipulated event. Home 5
records its ordered two holding ticks and the strict tick. Home 19
reads its own first strict comparison, with the preceding turns
identified from the matched reports of home 5. The other participants
have one holding tick each. Both words preserve the counts by home
and reserve label.

The proposal hazard for an oriented load setting is $x=13/1200$.
The chance to touch any remaining participant is successively
$7/20$, $67/240$ and $5/24$ for either word. This sums intervening
proposals that omit those participants. Such questions cannot move
the protected spare halves or change the relevant incoming hands.
On D the ready probability at the floor is
$p=\exp[-(3-\gamma)/16]$ and at 3.5 it is $q=p e^{-1/32}$.
The two holds have ready probability $q^4$. The strict setting
has ready probability $qp$. Thus before any work or phase answer
on the strict event both matched words have the same probability
per opening,

$$\frac{x^3}{(7/20)(67/240)(5/24)}q^5p=.00004629459498.$$

All fails count as misses. The four holding answers' distributions
conditional on their respective settings are independent of the
D orientations. The incoming and outgoing reserves at the strict
comparison are both identical across words, namely $(3.5,3)$ and
$(3.5,4)$ at 5 and 19. Both strict work answers have the same
scalar upper-sector probability vector $(2/15,2/15,11/15)$,
independently on the two hands. There are no work or phase
analysers on the holds. The calculation sums every strict work
outcome and evaluates the complete phase probability table from
the native pair branches.

The shorter match protects the homes needed for the later tag.
After a holding partner's required list is finished its spare half
could move on unrelated offers. For a stricter whole-placement
control, append two shared stable-face markers after the strict
event on 5's own history. The first contains 1, 5 and 19, and
the second 5, 15 and 19. Require each former holding partner's
next question to be its marker, and sum all marker answers.
This keeps all initially funded homes protected through the strict
comparison. No reserve half can transfer before it. The four
homes remain pending through the first marker, then three remain
through the second. Their extra address factors give the full
pretag probability $9.76343060\times10^{-8}$ for either word.
The markers have no outcome-dependent selection or work write.
Their native face comparisons are stable.

## The later tag and the same-axis control

The holding contact 5–1 uses port 5 and 5–15 uses port 0.
On D the admitted unitary on
the holder is the appropriate inverse or forward turn selected
by the sign. Its ready filters are scalar. Therefore the two
ordered products can give different rays to the native analyser
at 19, although every preceding price and ready distribution is
the same. On strict, both hands are D, so the joint sign is a
common scalar. The receiving hand at 19 is the one that had
stayed at 5 through the two holds.

| Sign at 5 | Strict setting | Tag 4, 1 then 15 | Tag 4, 15 then 1 | Difference per opening |
| --- | ---: | ---: | ---: | ---: |
| Vacancy | 0 | .0066397634 | .0352416617 | +.00000132411 |
| Vacancy | 1 | .2486810843 | .2032197079 | −.00000210462 |
| Double | 0 | .2202354666 | .2522993833 | +.00000148439 |
| Double | 1 | .0182259031 | .0030214644 | −.00000070388 |

The two conditional probabilities in each row use the same
earlier joint match rate. Both native phase replies of 0 and 3
split the complementary D weight in equal halves. A direct
native branch check agrees with the work-marginalized prediction.
Using the independently supplied identity energy-basis analyser
of the [two-half preparation](../SPEC.md) instead gives the same
tag-4 probabilities, with its tag 3 carrying the complementary
weight. The native analyser and the supplied energy analyser are
different instruments. These numbers compare their common tag.

As a control keep both initial questions on 5–1, with the same
holding setting. Require home 5 to be ready both times. In one
word the neighbour first answers ready and then waits, in the
other it waits and then answers ready. The first word has one
accepted hold followed by one skipped action and the second the
reverse. They match the same two participant counts and
price-conditioned answer distributions. Their complete pretag
probabilities agree at .00000328920848. The source's two scalar
filters and one turn on that axis give identical terminal phase
probabilities. For a vacancy and strict setting 0 the tag-4
probability is .0192450859 in either control. The code checks all
four sign and strict-setting cases. This control distinguishes
reordering noncommuting turns from reordering scalar filters with
a single admitted turn.

## Scope on the settled upper-only release

The original floor-price 5–19 opening has no spare halves to
fund either of these pre-strict holds. It can undergo the strict
comparison using the supplied energy analyser. All subsequent
loads are single, the only signed edge has magnitude one, and
all faces are stable. The code checks the 180 local settings on
this post-strict sector for both signs. No setting changes a
load or the field, and every later native work or phase analyser
requires a new single, which cannot occur here. The normal rule
has no extra quiet-contact work meter. Reserve transfers stay
within this sector, including ones leading to and away from
reunion. Consequently the actual upper-only ready answers,
reserve payments and their stopping events carry no information
about any relative D turn made after that launch. A new analyser
on the settled sector would be a supplied additional instrument.

The broader [finite-turn comparison](TURN_WORDS.md) distinguishes
other native internal rotation words, and the
[polarization experiment](POLARIZATION.md) observes an effect
of a D analyser on a subsequent paid motion after cancellation.
This small test supplies a particular 5–19 native pre-strict
comparison at equal placement and work probabilities. Its
phase-sensitive record becomes available at the strict event. It
shows why discarding the order of the native turns can lose
predictive information when that analyser is in the observable
protocol. In the archived post-split sector the specified price
and ready/wait reader never sees that analyser. A scalar phase
on the whole upper doublet remains invisible even in this new
comparison. An independently calibrated physical rotation, spin
and gravitational source remain open.
