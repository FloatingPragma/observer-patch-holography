# Can matter clocks predict when a field signal repeats?

On the settled pentagon, yes. Observer 0 changes the circulation
on a separate hexagon. The five observers compare local matter
phases before and after the change. They use these records to
choose **when to look again** on the original preparation. Two
signed field readings at that appointment predict those on the
changed preparation. The comparison works even when every
instrument changes its tick length.

This result uses the field interaction below. Two other
interactions give different readings on the same registers.
The [work comparison](WORK.md) asks what the neutral clock
can predict about adding a charged occupation. It includes a
separate test of motion around the face.

When the [second loop also moves](RELEASE.md), a single
mean rate can fail. The detector separates two sources with
the same initial clock reading. Keeping the separate rates
predicts the difference.

On [three faces with shared links](signal/README.md) each
end predicts the first time its detector resolves a pulse
from the other. The same test with separated loops gives
no detectable pulse.

The [two spinning probes](signal/HANDS.md) recover the
duration of a release without a service count. The same
calibration predicts a [charged spectral line](signal/SPECTRUM.md).
The [second spin](signal/PARTNERS.md) separates the electric
and global rules after the diagonal path cost cancels.

~~~sh
python -m model.candidate_laws.paired_seam.polarization.gauged.energy.field_clocks
python -m model.candidate_laws.paired_seam.polarization.gauged.energy.field_clocks --level 1 --records
python -B -W error -m pytest -q model/candidate_laws/paired_seam/polarization/gauged/energy/field_clocks
~~~

The [report](__main__.py) gives the addresses, settings, forecasts,
uncertainties and SHA-256 of each sphere. Only the wiring comes from
[the archive](../../../../../reciprocal_seam_v5/preparations.json),
release `20261203-electric-seams-v1`, seed 2026120113. These are
calculated outcome probabilities. They use neither detector data
from that release nor a Collider implementation of Paired Seam.

## 1 · What changes on a contact?

Start with the [local energy interaction](../README.md) with
normal ordering and the [settling pass](../settling/README.md).
Keep the same ports, counter, spin transport, matter sectors,
and cyclic links. Write $A$ for the contact adjacency,
$G=I+A/3$ and $F_x$ for the field share at home $x$. It includes
half the price $f(u)$ of each incident link at residue $u$, and
equal shares of each incident face term $-(U+U^\dagger)/2$.
Here $U$ adds one circulation. Keep the zero of field energy
fixed. Define the [variant](law.py) by adding

$$
 -\frac{\lambda}{2}\sum_{xy}K_{xy} F_x F_y,\qquad
 K=dI+b A/3,\quad |d|,|b|\le1.
$$

The matched choice is $d=-2/3,b=1$. The original has both zero.
The full square uses $d=b=1$. The products occur in both orders
with equal weights. They are Hermitian in the sum and preserve
the Gauss constraints and matter counts. Their range is two
adjacent stars including their faces. The matched quadratic
form has both signs. The choice below follows from a clock
comparison within this class. It supplies no ground state theorem.

On a fixed electric word, magnetic terms in the added square
contribute only a common scalar. A single face shift changes
the word. Two shifts return it only on the same face with
opposite signs. The diagonal price of the fixed field also
cancels from every comparison of matter words. In particular
the zero-field contact pass has exactly the same downhill
tests. On Levels 1 to 4, seed the first component at 0 with
positive sign. The [checked history](../settling/process.py)
gives counter 3 for $\lambda=1/256$ and 2 for $1/4096$.

## 2a · What the observers book

Use the pentagon through home 0, or the first hexagon through
it in the deposited order. On Level 1 these are $(0,16,12,8,4)$
and $(0,3,1,18,19,16)$. The [booking](law.py) chooses a disjoint
hexagon with exactly one contact to the test face, away from 0.
Add five units around it, leaving the opposite copy of every
link reversed. The distant control uses the same winding and
length with no joining contact. All changes have zero divergence.

Let $e$ be the vector of external electric half prices summed at
each home. Put $g_x=(Ge)_x$ and denote its mean on the face by
$\bar g$. For one joining contact on a face of length $L$,
$\bar g=f(5)/(3L)$. The reader receives neither price nor
coupling. These symbols describe the forward calculation.

### Comparing the gears

Each home uses a repeatable tick $t_x$ within one preparation.
The [apparatus](apparatus.py) changes every gear between the
two preparations. Each starts at its own preparation flag.
Use the [signed parity comparisons](../settling/CLOCKS.md)
in slots 0, 6 and 8. They are the first spin of a colour, the
charged weak component and the neutral component. Write $M_i$
for the magnitude of the on-site mixing in slot $i$ and
$S=\sum_i M_i$ over both spins.

On a directed contact $x,y$ compare the change in the reversal
of slot 6 at $x$ when slot 8 at $y$ is also reversed. Take
ordinary minus changed. Compare the converse using the same two
slots. Distinct components have no exchange term with each other.
The cross term of the normal ordered interaction gives

$$
 C_x=4\lambda t_x M_6 M_8/3,\qquad
 C_y=4\lambda t_y M_6 M_8/3.
$$

Their ratio reads $t_x/t_y$. The [reader](reader.py) requires
closure around the face and consistency along both arcs to
each observer. A vanishing interaction leaves this ratio
unresolved. No comparison supplies a universal time origin.

### Removing the cost of the probe itself

For slot $i$ let $D$ be its ordinary reversal per tick,
$C$ the decrease when its spin mate is reversed first and
$N$ the decrease when both spins of its component at all
three neighbours are reversed first. Write $W$ for the sum
of squared outgoing spin amplitudes in that row. The [word
energy](../settling/words.py) gives

$$
\begin{aligned}
 D/t_x &=2M_i[1+\lambda(2S-M_i-g_x)]+2\lambda W/3,\\
 C/t_x &=4\lambda M_i^2,\\
 N/t_x &=8\lambda M_i^2+4\lambda W/3 .
\end{aligned}
$$

The mate changes the local trace by $2M_i$. The neighbouring
changes add $4M_i$ to the shared trace and reverse every
incident exchange difference. Hence the hand

$$
 B_{xi}=D+3C/2-N/2=2t_x M_i(a-\lambda g_x),
 \qquad a=1+2\lambda S
$$

needs no supplied transport or counter. For a second instrument
prepare opposite parities within each spin pair everywhere.
The trace vanishes. Average the reversal with the oppositely
oriented reading after complementing every bit. Quadratic
matter differences cancel, giving the same expression with
$a=1$. This preparation is supplied after settling.

Convert each hand to the tick of 0 by the two arc comparisons.
Average the changed to original ratios in slot 6 on the face.
The result is

$$
 R=\frac{t'_0}{t_0}\left(1-\lambda\bar g/a\right).
$$

The local ratio at 0 alone is $R_0=t'_0/t_0$. The reader checks
the individual ratios with slots 0 and 8. The neutral slot also
serves in the gear comparison, so these checks share records.
All later field readings remain withheld.

### Why the entire loop follows this rate

Keep all 13 circulations coherent on the face. Monitor the
other occupations and exterior links. The counter stays
uniform. Let $D_\Gamma=L\,{\rm diag}(f)-(U+U^\dagger)/2$.
Each variable share on the face is $D_\Gamma/L$.
A different face changes at least four exterior links. Two
distinct faces share at most one edge. Thus exterior magnetic
shifts in the product either leave the monitored sector or
return with a scalar. The matter trace gives the same $a$
as the parity hand. Since the face has no chord, the row
sum of $K$ within it is $d+2b/3$. Up to a common scalar the
entire projected generator is

$$
 H_\Gamma(e)=(a-\lambda b\bar g)D_\Gamma
 -\frac{\lambda}{2L}(d+2b/3)D_\Gamma^2 .
$$

At nonzero coupling and contact, require $t'_0 H_\Gamma(e)$
to equal $R t_0 H_\Gamma(0)$ modulo a scalar. Two-step entries
of $D_\Gamma^2$ equal $1/4$ where $D_\Gamma$ vanishes. The
square coefficient must vanish. One-step entries then force
$b=1$. This fixes $d=-2/3$ within the stated class. It works
for any disjoint electric background. Dividing by $R_0$
isolates the field effect when $g_0=0$. A chord, a source on
the face or moving spectators require separate calculations.

## 2b · Scope of agreement

The [detector test](DETECTION.md) gives rate comparisons on
the booked interventions and held surroundings. The normalized
change $R/R_0$ on the settled pentagon is about 0.999065 at
the stronger interaction and 0.999881 at the weaker one. The
distant control gives one. These ratios agree across the four
sizes because the number of joining contacts stays fixed.

[Hush](../../../../../hush/README.md) uses corner coins to
read a propagating field. Here a separate matter apparatus
times one circulating field. The two laws have different
fields and different contact dynamics. A clock beside a
propagating signal on one process, tested against independent
return delays and free motion, remains open. These records
alone assign neither a metric nor a proper time.
