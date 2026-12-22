# A second clock route through actual contacts

**1 · 2a · 2b.** The preliminary [version results](times.json)
show first-access reversals, so test a different route already
used on [Shuttle](../../unison_shuttle/range/README.md).
Same two full settled Thread deliveries, final one-vacancy
interval, active clocks and reported path as in [the timing
plan](TIME_PLAN.md). Keep the histories, origins 0 and 1279
and hypotheses separate. Use the actual appointments through
active close T, opening at 0. All three contacts transmit both
inputs to both outputs in local order even if nothing moves.
Keep local order and no extra links. No signal speeds are measured
by this convention.

Calculate the latest ancestral local close p and earliest
descendant local close f at each reference for every vacancy
close. Either may be censored. Include identity. Use only
bounded events where both exist, check monotonicity along the
whole path, and repeat with an independent traversal. Store
both arrays. Test a **faithful** causal interpretation in an
inertial flat chart in which the absence of a path between these
events means spacelike separation. Use one reference write as
one unit of time. Then p ≤ t−r < p+1 and f−1 < t+r ≤ f
off the reference. Use the same outer bounds including local
events.

1. Without a direction map or assumed radius, test a common
   proper interval of one per consecutive vacancy close. For
   every ordered pair i,j the squared elapsed proper time is
   bounded by $(1+p_j-p_i)(1+f_j-f_i)$. Minimize the corresponding
   upper rate over all spans.
2. Separately supply the same round face directions at 0, and as
   a separate hypothesis at 1279. Subtract the minimum product
   of radii times the squared angular chord for each pair. Report
   whether a causal path is still possible even at zero rate.
   If contradicted bound how much common direction or timing
   tolerance is needed on an explicit offending pair. Compare a
   fixed direction. These are necessary tests only. A failure
   may concern causal completeness, calibration, observer frame,
   association of ticks, angular map or metric.
3. Drop the inference from absent paths. Exhibit or exclude a
   small positive-radius embedding of the observed vacancy and
   reference comparisons for the forward implications alone.
   No inference to physical size, free motion or gravity from
   a chosen scale.
