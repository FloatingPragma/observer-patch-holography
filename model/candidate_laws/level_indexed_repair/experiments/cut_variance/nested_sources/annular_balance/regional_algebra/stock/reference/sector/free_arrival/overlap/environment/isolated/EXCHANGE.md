# Predicting the first different exit from a single release

**2a and 2b · Bounded Level 202, opening 1520.** Keep all 6,281 exterior observers' original paid records identical. Move one original grant inside the region from observer 0 to observer 3. On a subsequent unmarked launch at 159, the first three journeys into and out of the region agree on the crossing contacts. On the fourth, **193 receives from 150 in one preparation and 93 receives from 64 in the other**. A calculation that puts the changed grant *last* predicts both contacts using the entrance list of just the first arm.

## Why the grant can go last

Take a finite set of fully occupied working homes with the same initial issue positions on both arms. Each pays a surplus through its next cyclic door. Every home has a path to the outside. Count each outward crossing separately by directed door, with no unobserved outlet. Stop the interior calculation at each crossing and treat each subsequent inward crossing as a new unit at its interior recipient. This is a decomposition of the recorded transfers. No physical hold or new source is needed on the original flight.

Let $X(g)$ be the vector of outward counts from initial grants $g$ in this interior calculation. The finite settlement theorem (`PayRule/Settlement.lean`, `work_final_eq`) allows the grants to be processed in any order. Individual journals can change. The issue counts, hence the counts on each cyclic door and the final door positions, agree. Each added unit gives exactly one outward payment when cleared separately. An endless path would visit some home infinitely often, use every door there infinitely often and continue along a path to an outlet.

Use $a,b$ for the two vectors of original interior grants **including prior entries from outside**. Identical completed exterior books give equal prior inward counts and $X(a)=X(b)$, since every crossing is recorded. In particular $|a|=|b|$ in total units. Let $c$ be the componentwise minimum and $k=|a-c|=|b-c|$.

Given the same later entrances $h$ up to a chosen comparison, the two vectors of *later* exits differ by
$$
 [X(a+h)-X(a)]-[X(b+h)-X(b)]=X(c+h+(a-c))-X(c+h+(b-c)).
$$
In two copies, clear $c+h$ first. The two residual grants each give exactly $k$ exits, so the sum of positive count differences is at most $k$. For $N>0$ common entrances the two normalized exit distributions are within $k/N$ in total variation, even if individual contacts differ on many visits.

For a single displaced grant the residuals are unit inputs at two homes. At the first disagreement, all previous outward doors have agreed individually. The two residual launches must therefore pay through **exactly the two differing doors in their respective order**, by equality of the differences of two unit vectors. Test successive entrance prefixes from arm A until the reordered pair first differs. This also determines the index of first disagreement in arm B. Until then, a single surplus outside follows the same exterior doors, since its start and the original exterior issue positions are identical and no other grants or operations intervene. Only the sequence of contacts is being predicted. Payloads and times need their own evidence.

## Why only one launch changes the first exit

There is a sharper test for a single displaced grant. Clear the common inputs $c$, including all original inward contacts. Either residual grant alone must exit at the same door $\rho$ since $X(a)=X(b)$. On a separate copy after $c$, let just the new input at $h$ go first. Call its exit $\sigma$. Write $x$ for the actual exit of the new input after a residual grant, $y$ for that grant's exit if it goes last, and $e$ for a unit vector indexed by outward door. Then
$$
 e_\rho+e_x=e_\sigma+e_y.
$$
If $\sigma\ne\rho$, necessarily $x=\sigma$ and $y=\rho$ in both preparations. **Only a shared prospective exit can allow a response.** If $\sigma=\rho$, then $x=y$ for each placement. The common exit test is necessary, and both reordered launches decide whether the contacts really differ. This applies again after each matched prefix, updating $c$ with those later entrances and recomputing $\rho$.

On the same opening and cut, keep a grant at 3 and put the other at 9 or 4. All prior exterior books match again. After clearing the grant at 3 and the thirteen common inward payments, the two residual grants would each exit at $66\to45$. Of 35 interior recipients along the rim, **only 66** gives that prospective exit from the common preparation. The only eligible contacts are $45\to66$ and $95\to66$. Put the entry at 66 first, then move 9 or 4 last in separate copies. The resulting exits are $64\to93$ and $26\to45$ respectively.

For independent launches from all forty exterior neighbours, use the prior exterior issue positions to predict the first entrance. Five journeys never enter this region. Of the 35 that enter, only the release from 95 first enters at 66. The [archived books](../all.json.gz) confirm the exact first crossing and first exit on both arms for every launch, including the absences through clearance. This is a retrospective test. Agreement on the first exit leaves later encounters open.

## A test and the limit of the bound

Take the 145 homes through contact depth 8. Preparation A funds 0 and 4, B funds 3 and 4. All exterior books match byte for byte. The [source adjustments](../README.md) give 13 common inward payments and 15 outward payments on each arm. The only changed last issue direction is at 0. The [unmarked launch](../all.json.gz) from 159 has 223 matching transfers before 0 pays 5 on A and 3 on B. Transfer indices label the path, with no conversion to elapsed time.

| Number of entries so far | Latest inward contact | Reordered donor 0 | Reordered donor 3 | Actual exit A | Actual exit B |
|---|---|---|---|---|---|
| 1 | 45→26 | 66→45 | 66→45 | 26→45 | 26→45 |
| 2 | 45→66 | 26→47 | 26→47 | 26→47 | 26→47 |
| 3 | 47→30 | 26→47 | 26→47 | 30→47 | 30→47 |
| 4 | 47→26 | 150→193 | 64→93 | 150→193 | 64→93 |

Equal reordered contacts before the split predict agreement only. The fifth entrances differ, 193→154 and 93→64. Both flights have eight exits, with disjoint last five exit lists. Their total variation is $5/8$, exceeding $1/8$. The equality of the number of entrances alone does not extend the bound to the whole flight. The two preparations and launch were selected retrospectively.

## A complete sweep cancels every count difference

On a reciprocal three-door interior, suppose the last issue at every home points along a chain ending outside. The replay checks this on both preparations. Admit one unit along each inward contact, in any order, clearing to a first exit each time without resetting between admissions. Then every interior door pays exactly once, every outward contact occurs once, and each home regains its original cyclic position.

To prove this, count all scheduled inputs from the outset. No first fourth issue is possible. Up to that issue the home could have received at most three units, one per incident door including the scheduled inputs. Three issues everywhere balance all arrivals. If some issues are omitted in the actual clearing, their per-home departure and internal arrival counts must balance by subtraction. No outward issue is omitted since the number of inputs equals the number of outward doors and no door is used twice. Any home missing issues therefore misses its third issue, through its original last door, and that door leads to another home missing issues. Finiteness forces a cycle, contrary to the hypothesis.

For the 57 inward contacts, a stopped calculation ordered by increasing interior recipient then exterior payer has eleven differing exits by position on the 0 versus 3 test. Descending order gives none. For 9 versus 4 the corresponding counts are zero and ten. Both orders restore both preparations. These are calculations from the recorded cyclic positions, separate from the archived free flight.

**Gravity implication.** Matched prior exterior readings do allow a changed return through ordinary contact with the interior. For a prescribed incoming stream, relocating a fixed number of grants cannot maintain a nonzero change in the normalized exit counts as the exposure grows. A balanced sweep rules it out exactly. This excludes that instrument as a source of persistent focusing under those conditions. A changed angle, calibrated duration, free fall or a maintained source requires a separate comparison. No observer-independent time, length or field enters the argument.

Run `python3 -IBS exchange.py` for the [replay](exchange.py).
