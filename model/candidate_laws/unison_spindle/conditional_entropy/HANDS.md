# Do settings affect the answers if the transfers stay the same?

**2a · Both clocks give a detectable response on the new
panels.** This comparison isolates a change in the answers
that a field reconstruction from the scalar transfers alone
would miss. It does not rank Spindle and Loom.

[Plan](PLAN.md) · [Prediction](pair.py) · [Matched readings](matched.json)
· [Earlier readings](archive.json) · [Reproduction](REPLAY.md)

## A random setting already in the journal

Use the [active clocks and two deliveries](README.md#the-count-in-the-transactions)
through write 24 or the earlier active stop. Omit write 1.
Read the transactions on edges that are last for both homes.
Require that each home changed load at some contact in the
write. The [journal rule](../../../archived_laws/unison/versions.py) then
requests both signs. This condition is read from the load
words before reading the signs.

Write $x=|lo-hi|/\sqrt{12}$. The opening meters have the
same incoming mean and independent Gaussian errors of variance
6. Under this instrument $x$ is half normal, independent of
the winner and the opening average. Only the first contrasts
initialize links. Later magnitudes enter the
[hand rotation](../../unison_loom/law.py), while the gains
alone drive the link update given the preceding links.
Changing the magnitude with sign fixed preserves all later
load words, stopping flags, electric means and loop means
when the other settings are held fixed.

After the terminal turns and possible exchange, both homes
are measured. The [read](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_weave/law.py) resets
the two hands independently of their answers. The changed
rotations therefore have no later effect on those hands or
on any other hand. This includes delivery through the local
seal. The hashes of changed reports can change. Given the
content they add no independent choices.

Fold $u=\operatorname{erf}(x/\sqrt2)$ at $1/2$. Given
$\min(u,1-u)$ the upper or lower choice is fair. It is
independent across encounters conditional on the unaffected
settings. For each clock, compute the two predicted pair
probabilities $a_0,a_1$ of the *recorded* answers. Both
hands enter the same pair probability. Direct matrix products
and an [independent expansion](../clock.py) agree to within
$7.2\times10^{-12}$ on all the forecasts. For each clock all
other forecasts agree between arms. The [control](test_records.py)
omitting one reset triggers a failure.

## Read the signs once

If the answers are independent of the fair index $b$ given
the folded settings and controls, $2a_b/(a_0+a_1)$ has
conditional mean one given the answers. Use the product
over pairs under the joint null of independence of the
indices from the readings. The separation by resets prevents
earlier indices from changing later settings or answers.
For the blank use the next independent index at every other
pair, dropping an unmatched last pair. For reversal use
$1-b$. Also compare the likelihood of the delivered signs
under their own clock to the other clock at the same settings.
Under the rival clock that likelihood ratio has expectation
one. These tests assume the specified independent continuous
instrument and sampling model. Numerical implementation
uses the stored finite precision. An alternative setting is
a prediction only.

| Panel | Pairs | Log score | Reversed | Blank | Log ratio against other clock |
|---|---:|---:|---:|---:|---:|
| Spindle, original | 2,648 | 125.16 | −420.39 | −73.39 | 519.04 |
| Spindle, clock | 1,217 | 51.31 | −186.24 | −16.34 | 234.10 |
| Spindle, validation | 4,658 | 225.28 | −761.28 | −165.23 | 828.48 |
| Spindle, receivers | 4,579 | 174.90 | −753.22 | −157.99 | 854.46 |
| Spindle, extra | 3,149 | 156.58 | −538.80 | −105.44 | 626.47 |
| Spindle, new | 805 | 52.13 | −176.98 | −26.79 | 146.57 |
| Loom, same new bookings | 805 | 37.92 | −160.90 | −12.10 | 156.28 |

The log threshold $\log(200\cdot4/0.01)=11.2898$ uses
Markov's inequality and a union bound over 191 sets within
the budget. All seven pooled panels resolve a dependence.
Only three earlier individual scores pass this threshold
for setting dependence, L2-108093, L2-788093 and L2-792093.
None of the eight new individual bookings on either law
does. No reversed or blank score crosses. Earlier panels
are exploratory. The new arms share settings and count as
separate comparisons. No observer combines experience from
different spheres.

A dependence of the answers need not by itself identify
the entropy response of a particular register. The
[finite comparison](LABEL.md) computes that response for
two nested choices on one delivered preparation.
