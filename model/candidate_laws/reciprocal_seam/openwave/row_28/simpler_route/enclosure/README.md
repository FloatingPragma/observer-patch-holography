# Can two one-sided bounds identify the horizon?

The [extra reads](extra/README.md) exclude the specified complete encoding with four reads and signs set in advance, or with two reads even when all birth signs can be chosen. Four reads with freely chosen signs and unrestricted nominations remain undecided.

**Yes, if both concern the same observers and the same physical cut.**
A geometric lower bound and a coding upper bound can suffice. The
two-copy experiment below rules out one proposed encoding of the full
horizon. It leaves the physical screen identification open.

[Scalar proofs](Enclosure.lean) · [Numerical certificate](record.json) · [Reader](read.py) · [Controls](test_read.py)

## What the two comparisons must establish

Use observer 0 (1597151118) in a proposed late, static de Sitter
description. Write N = 20 × 4²⁰² and p = P★/4. Measure all three
areas below in the **same units**, dividing by 4 N ℓP². The nominal
screen has value p, the measured spherical section has value S, and
the enclosing horizon has value B. No observer needs to convert any
of these quantities to metres.

* **Geometry.** Establish that the cut is a round section in the
  closed static patch of this receiver, with proper area at least
  the full calibrated screen area. For a stationary shell the ratio q
  of local to central elapsed times satisfies S = B(1 − q²) by the
  [shell theorem](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L94-L132).
  A limiting cut requires continuity of this area relation.
  This gives p ≤ S ≤ B.
* **Information.** Independently establish that every required horizon
  alternative can be carried by an instrument with log message count
  per owner at most p. The quarter-area identification must supply
  **B ≤ log M / N** for the M reliably distinguished alternatives on
  that instrument, up to stated finite errors. An entropy maximum
  that only bounds log M from above has the wrong direction. The
  [carrier theorem](../../../../../../../paper/tex_fragments/PUBLIC_RECORD_CAPACITY.tex#L172-L204)
  restricts an admitted alphabet. It supplies no map of this horizon
  to that alphabet. Require the same quarter-area coefficient as for
  [ordinary gravity](../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L4172-L4182).

The inequalities force B = p and q = 0. The [area implication](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L29-L54)
then gives Λ ℓP² = 3π/(N p). With S ≥ (1−a)p and B ≤ (1+b)p
instead, (1−a)p ≤ B ≤ (1+b)p and B q² ≤ (a+b)p. For 0 ≤ a < 1
and b ≥ 0 the inferred Λ lies between 1/(1+b) and 1/(1−a) times
the nominal value. All gain, pixel, decoding and log-cardinality
errors have to enter these bounds. The [displayed decimal](../CRITERION.md#route-a--prove-the-one-physical-identification)
is a calibration value, with no exact integer message count implied.

The [cosmology paper](../../../../../../../cosmology/oph_cosmological_vacuum_and_structure_formation.tex#L148-L158)
gives just the one-sided implication from an entropy ceiling. The
[spherical census](../../../../../../../paper/tex_fragments/DISCRETE_SPHERICAL_CAPACITY.tex#L22-L36)
counts cells. Neither proves the proper area or the encoding
requirement above. An ordinary static reflector with nonzero lapse
would give S < B, a falsifier of the joint identification at S = p.

## Can the light survey supply the lower bound at zero lapse?

No. The [complete-sphere comparison](https://github.com/muellerberndt/large-defect-collider/blob/1a06d089ea593c5766fc8b0a6a825542faca4f7b/science/sphere_light/NOTES.md#L9-L16)
uses a declared step schedule. The [1.633991 square light ticks per owner](https://github.com/muellerberndt/large-defect-collider/blob/1a06d089ea593c5766fc8b0a6a825542faca4f7b/science/sphere_light/NOTES.md#L50-L59)
is a diagnostic of the spectrum. Even granting a finite centre-timed
optical area O for a stationary shell, its [proper area](../../area_identity/README.md#eliminate-the-proper-area-conversion)
is q² O in common units. Holding O bounded as q tends to zero makes
S tend to zero. A positive limiting horizon area would require O to
diverge. The static relation at q = 0 is a limit, with no stationary
clock on a null surface. The [timed respondents](../../record_ball/capacitor/front/README.md)
also fail the tested spherical work assignment. There is no independent
lower bound p on S from either instrument.

## A stronger test with two copies

At the first complete Level 1 grant from a newly formed pair, sender
25 and partner 66 have charges −3 and 0. Sender 25 uses receiver 27.
The two exposures are 97 and 181 on trial 5. On simulated alternatives
at the same addresses the pair reads 96 and 180 for trial 0, 98 and
182 for trial 25, and 107 and 191 for trial 2. Trials 1 and 3 each
reproduce both exposures of trial 5. The count reader distinguishes
four labels. The [primary sign](../../../../coupled/electric_run.cpp#L132-L140)
is fixed before the [trial](../../../../coupled/coupled_run.cpp#L199-L244).

Consider the [counted terminal comparison](../../counted_pool/README.md#which-observers-and-messages)
on the Level 202 graph. Allow arbitrary offers and priorities, even
chosen after the loads. Freeze this primary preparation. The word is
chosen independently **after** formation, and all strict signs may
be shared freely. The sender may use them when choosing a trial.
Pool all recipients, both exact counts and two fresh matched reads
of the **same** chosen trial per grant. The receiver may choose its
analyzer separately on each read using previous results. No other
measurements, new trial commands or subsequent writes carry the word.

In this experiment the primary signs convey no additional chosen
bits. Even if a sign is random, use its actual distribution for the
reference and a separate conditional reference given its value.
The common sign probabilities cancel in the likelihood ratio.
A uniform conditional upper bound on the moment remains valid on
averaging by [shared_record](Enclosure.lean). In this way the sender
and reader can both adapt to the signs. The earlier experiment also
allowed each sign to be **selected as part of the message**.

For k strict formations, g grants and f grants on formed stocks,
the [conditional moment proof](../../counted_pool/README.md#counting-the-messages)
and [finite likelihood bound](../../terminal_capacity/Terminal.lean#L51-L94)
now give, at success s ≥ 0.99 for each message,

    M (s/2)⁵ ≤ H^(g−f) F^f,      H ≤ 4.3165614,   F ≤ 8.1293572.

The reader rechecks both bounds by scanning all 120 charts and 157
trials. One sibling reservation gives g/N ≤ 1/4 and f ≤ k. Use the
same independent (1,5,1)/7 load draws outside at most 91,149,111
predetermined sites and the same fresh conditional detector law as
the counted experiment. With failure probability below exp(−400)
over this preparation, k/N ≤ 0.051421. This is separate from the
decoding threshold. The deterministic seed does not prove those
independence assumptions.

    log M/N ≤ log(H)/4 + 0.051421 log(F/H) + 5 log(200/99)/N
            < 0.398166 nats per owner

Here H and F on the last line denote the certified upper endpoints.
The nominal p is 0.40774206035. At zero allowance for missing horizon
information, the instrument could enclose at most **97.6515%** of
the nominal proper area even at q = 0. At positive q multiply that
ceiling by 1−q². A full cut would need over 0.009576 further nats
per owner through another channel, or a change in the identification
or its errors at least that large.

**Controls.** Gift the sender every strict sign as an independent
input and the factor 2ᵏ returns. The ceiling rises to 0.433808.
It no longer excludes a full nominal cut at q = 0, but even that
larger instrument requires q < 0.24513 for a full cut. Letting the
two copies carry different trials would give sixteen count pairs
instead of four. These distinctions are essential. A bound on chosen
words after formation does not bound the repertoire of spontaneous
formation outcomes, initial preparations or arbitrary later protocols.
This experiment rules out only the stated full-horizon encoding.
It gives no measured value for B or Λ.

## Replay

Release `20261203-electric-seams-v1`, Level 202 radius-7,904 manifest
SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
[The receipt](record.json) includes the complete sphere manifest and
Level 1 archive hashes. Run from the research root.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/simpler_route/enclosure
m=model.candidate_laws.reciprocal_seam.openwave.row_28.simpler_route.enclosure
python3 -B -m "$m.read" | diff - "$d/record.json"
python3 -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Enclosure.lean")
~~~
