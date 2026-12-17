# A message predicted by a separate exchange reading

**2a · Fork 204.** Let $q$ be the fraction of opportunities on AC. Measure a
signed exchange contrast $r$ on independent copies. A fixed two-letter
echo delivers **$q r^2$ recoverable classical bits per attempt** for fair
letters, counting all failures. The complement locates each missing letter
on an outside trial. This is an exact observer comparison with a specified
sender, receiver and gate sequence.

## Which observations supply the inputs?

[Registration](../sky/sky.py) checks the Level 202 shot 0 manifest,
[111-home extract](../returns/sites.json), oriented electric readings and
the six distinct homes in 28 views. The hashes are in [result.json](result.json).
Add 1600534000 to these suffixes.

| Path | D | B | A | C | H | J |
|---|---:|---:|---:|---:|---:|---:|
| Home | 782 | 777 | 730 | 731 | 728 | 776 |
| Field to next seat | 0 | 0 | 0 | 0 | +1 | |

Use [the primary guard](../journey/README.md#which-readings-belong-to-the-archive).
The archived outcome is D. On matched trials the **incoming** AC load total
flags outside before the final split. Reweight this flag only. Prepare a fresh
letter independently, after the flag, using a swap or identity from the sharp
exterior placement when available. No letter controls acceptance. The receiver
gets neither the source settings nor the earlier placements. Replays below
use fresh copies, private encoding, consecutive isolated visits, countable
local stops and detector settings as supplied follow-up apparatus. They do
not use appointment priority as proper duration.

## A signed reading and a withheld return

Orient two disjoint triples from their starting seats, $(A,B,D)$ and
$(C,H,J)$. In either triple digit 0 visits its first link and digit 1 its
second. Read the word left to right. The [v5 release](../../../../../SPEC.md#release-and-detection)
on a neutral and vacancies gives the visit
$T_j=((1-i)I+(1+i)S_j)/2$ up to a common phase. Here $S_j$ swaps those
seats. The electric term is common even on HJ. Two visits implement the
transposition and three implement the inverse visit up to phase.

1. On a calibration copy launch from seat 0 of one triple. Apply $U$.
   Use two vacant helpers of the opposite triple and the
   [four-home X analysis](../sky/sky.py) on the first two seats, after
   permuting the helpers into place. Record plus, minus or a hit on the
   third seat. Score the spectator as plus. If $U|0\rangle=(a,b,c)$,
   the mean is
   $$r=2\Re(\bar a b)+|c|^2=\langle 0|U^\dagger S_0 U|0\rangle.$$
   Repeat on the other triple. These readings use no echo returns.
2. For an outside trial apply the same word on **both** triples, then
   $S_0$ on both, then the inverse words. The starting-seat amplitude of
   each is $r$ with the same overall phase. For an inside trial omit
   these operations. In either case permute $(D,B,A,C,H,J)$ to
   $(A,C,H,J,D,B)$ by the same adjacent swaps, with entries denoting
   previous contents. Inspect D and B only.
3. The two-by-two returning block on an outside input is $rI$ up to phase,
   including on a coherent input. An inside input never reaches either
   receiving seat. Thus each letter arrives correctly with probability
   $q r^2$, otherwise a blank is recorded. There is no wrong-letter event.
   The blank probability is independent of the letter. The information
   delivered is $q r^2$ times the input entropy in bits, maximized by
   fair letters. This counts the classical erasure channel per trial.
   If a blank is possible, guaranteed one-use zero-error transmission of
   a bit fails. No quantum coding rate is inferred.

For the complement write $U^\dagger S_0 U|0\rangle=(r,s,t)$. Away from
the receiving seats the A letter has amplitudes $(s,t)$ on $(J,H)$ and C
has the same amplitudes on $(A,C)$. Local loads separate the two missing
letters without any phase read. Given outside and no arrival, the total at
A and C alone is the C indicator. An original inside input also goes to
H or J. Without the pre-message flag it overlaps the A nonreturns.
Consequently the echo redistributes a message over the six homes. The
full six-home opportunity remains $q$ for a flagged observer.

## Exact controls and independent simulations

Mark the position immediately after $U$ on another bank. The return becomes
$2|a|^2|b|^2+|c|^4$ conditional on outside. [Exact arithmetic](echo.py)
keeps Gaussian integer numerators over powers of two. A contrast of $3/5$
cannot arise exactly in this class of finite unmarked words. Each entry
below is conditional on outside and the two letter probabilities agree.

| $U$ | Signed $r$ | Coherent return | Marked return |
|---|---:|---:|---:|
| 0 | 0 | 0 | 1/2 |
| 001 | 1/2 | 1/4 | 1/4 |
| 0101001 | 19/32 | 361/1024 | 645/1024 |
| 01 | 3/4 | 9/16 | 5/16 |
| 0001011 | 7/8 | 49/64 | 21/64 |
| 0011 | 1 | 1 | 1 |
| 0001 | −1/4 | 1/16 | 5/16 |

The [receipt](result.json) retains both signed calibrations and every
six-seat histogram. Each bank simulates $N=2^{22}$ independent draws.
For $q=1/4,1/2,3/4$ the largest error across 42 held letter readings
versus $q\hat r^2$ was 0.000517 or less. Let
$\epsilon=\sqrt{\log(196/10^{-6})/(2N)}$. The simultaneous Hoeffding
bound for 14 minus frequencies and 84 return frequencies gives signed
errors at most $2\epsilon$ and prediction errors at most
$(1+4q)\epsilon$, except with probability $10^{-6}$. The exact comparisons
are separate from this sampling check.

**2b · Scope.** Where the [angular survey](../sky/PLAN.md) independently
measures the coefficient $q$ and uses $|r|$ as polar radius, this detector
tests its proposed angular area divided by $4\pi$. Identifying that area
with proper area at fixed volume needs the geometric calibration. The
routing proof gives no unrestricted rim-capacity bound.

Replay at the RER root. [Tests](test_echo.py) include an independent
three-place calculation for all 511 words of length at most eight.

~~~sh
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.echoport.echo
.venv/bin/python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/echoport
~~~
