# Where does the missing work go?

**The same contact action can accompany two different conserved readings because the ends receive different momentum.** On the five-holder guide the two integrated readings are 7 and 6. The active contacts account for 4 on both. The wall contributions are 3 and 2. A pulse in flight also needs the change in the first moment of momentum. All three terms follow from the ordered v4 interaction.

[Observer records](stress_balance.json) · [Replay](stress_balance.py) · [All colour inputs](test_stress_balance.py) · [Lean balance identities](StressBalance.lean) · [One holder’s history](history_stress.md) · [Interior probe](lapse_action.md) · [Moving groups](stress_motion.md)

## 2a · What to compare

On the Level 4 [registered path](shared_relays.md) use 291–290–481–483–480, equal-charge colours, fixed exterior, and the first two alternating layers A and B. Use release `20261203-electric-seams-v1`, seed 2026120113 and manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Each participant counts continuing records, including waits, from the agreed release. The launches, common orientation, fresh copies and analysers are supplied follow-ups. No full record of an intermediate colour is left in a continuing trial.

* Measure the [first colour replies](first_replies.md) at each origin. The difference of the hit rates with a ray and a blank on the three paths, at three ages, recovers the five local scores q. At B mirror the sender order. These readings use up to four further records on separate copies.
* For every active link measure a [local repeat](live_source.md). Its probability r gives the odd probability p = 3−4r. Values reported for inactive links use a separate isolated contact and are unnecessary for the balance.
* On other copies resolve all nine outcomes of the [regional analysers](regional.md) at release. Test the conditional entropy predictions below. A directional setting here is an instrument choice. Realizing it by a moving observer in a shared geometry remains a separate test.

## 1 · Local balance including each end

Use one link and one matched visit as the units of this discrete calculation. Set the signed momentum mᵢ to +qᵢ if the active contact would be on the left, −qᵢ if on the right, extending the matching through each end to set the sign on waits. Thus each sign reverses on the next visit. Write dᵢ for the active odd probability at that holder, or zero on a wait. These are dimensionless readings. Subtract common electric offsets throughout.

On each face between holders define a rightward energy current J and rightward momentum current K.

| Face | J | K |
|---|---:|---:|
| Active contact | 0 | −2p |
| Inactive contact L–R | (qᴸ−dᴸ) − (qᴿ−dᴿ) | (qᴸ−dᴸ) + (qᴿ−dᴿ) |
| Outside an end | 0 | twice that end's d |

The outside value is the momentum exchange required at the reflecting end. No extra observer or store was added. Let prime mean the next origin. For an inactive contact the [ordered swap calculation](source_transport.md) gives qᴸ′ = qᴿ + dᴸ − dᴿ and qᴿ′ = qᴸ + dᴿ − dᴸ. An end in an active pair keeps q = 2p. These imply, with left and right now the two faces of **one** holder,

    q′ − q = J_left − J_right,       m′ − m = K_left − K_right.

Define the centred longitudinal components

    E = (q+q′)/2,     F = (m+m′)/2 = (J_left+J_right)/2,
    S = (K_left+K_right)/2,          E−S = 2d.

The equality of momentum density and energy flux and the last identity hold locally, including at waits. E−S is minus the trace in signature (−,+). The operator equalities hold on arbitrary inputs. No product assumption is used. The [tests](test_stress_balance.py) multiply all columns of the 243-dimensional colour space in both orders, together with shorter paths and an even six-site path. The [Lean file](StressBalance.lean) proves the scalar implications from the transport rule. This is a conserved symmetric stress on a path with momentum exchange at the ends.

**Connection to the source action.** On one layer the [ordered exchange action](../../SPEC.md#the-local-comparison) has duration derivative A = (π/2) Σ_active p in radians. Thus

    (π/8) Σ_sites (E−S) = A.

This is a trace calibration, since each active pair contributes at both sites. A uniform rescaling of durations cannot generally measure Σ E alone. For sites centred at −2 through 2 let R = Σ i mᵢ using those signed positions. Summing the momentum equation with these weights gives the exact finite relation

    Q = Σ q = 4 Σ_active p + (5/2)(K_left_wall + K_right_wall) + R′−R.

On a path of N sites the coefficient is N/2. It comes from the moment arm (N−1)/2 plus one half at each boundary. On this five-holder release there is one active outer pair with probability o and one inner pair with probability i. The first two terms become 4(o+i) + 5o. This derives the [observed 9 and 4 weights](exposure.md) by including momentum flow.

## A control for each contribution

Use [X and Y](score_clock.md) and [two moving launches](source_transport.md) on this same path. The table compares independent instruments at the first visit. The entries are in odd-sign units.

| Input | Contact trace | Wall contribution | Change of R | Total Q from replies |
|---|---:|---:|---:|---:|
| X | 4 | 3 | 0 | 7 |
| Y | 4 | 2 | 0 | 6 |
| Minus | 1.2 | 1 | 1.2 | 3.4 |
| Plus | 1.2 | 1 | .4 | 2.6 |
| Unread mark | 1.2 | 1 | .8 | 3 |

The second visit gives the same totals. Both moving launches then have 2 in contact trace and 1.25 at the wall. The changes of R have opposite signs, .15 and −.65. The [interior mark test](lapse_action.md) independently reads the stationary pressure without inspecting either end.

## A modular comparison at three settings

At each site write q = d+2x and q′ = d+2y. On an inactive face x is the odd rate after one adjacent turn on the local side and y after the turn on the other side. The absent turn is identity. At an end engaged in a pair x=y=d/2, implemented by a half chance to ask the pair. Thus x and y are nonnegative. For example E+S ≥ 2|F| before reference subtraction. With σ the matching sign of m, for |v| < 1,

    (E − 2v F + v² S)/(1−v²) = d + b x + y/b,     b = (1−σv)/(1+σv).

Use the three [regional spatial weights](regional.md) on these analysers. Each of d, x, y carries its displayed multiplicity. Multiply by four to get integer tickets for v = 0, ±3/5. Draw one of 2,400 tickets uniformly. Unused places give deterministic skips. The receiver knows the setting. Compared to the earlier instrument this uses the two ends of a **time interval**, with a different normalizing budget.

At the common reference every asked pair gives a uniform distribution within each sign. Hence the derivative of the conditional entropy on mixing a preparation into the reference equals s/600 times the weighted variation of the contraction, with s ≈ .55007253 from the reference pair. The [receipt](stress_balance.json) compares slopes from the full outcome tables to predictions using only first replies and repeats. In the outer region, minus less plus gives **.03813836** at +3/5 and **.00238365** at −3/5. The exact ratio 16 comes from a left-moving difference of .8, with no change in contact trace. Reflect both the preparation and the matching while keeping the chart orientation fixed and the two settings exchange answers. Dropping F would predict equal readings.

With absolute error ε per first match or repeat, each q costs at most 56ε by the six-setting decoder. Each of E and F costs at most 56ε and S = E−2d at most 64ε. Hence each contraction costs at most 229ε on these settings. With s calibrated below .5501, the largest spatial sum 70 gives an error below 30ε on any two-arm predicted slope contrast. At ε = .00001 even the smaller difference resolves at that prediction error. Uncertainty in the entropy readout or reference requires its own allowance.

## 2b · What this establishes for gravity

The interaction supplies longitudinal momentum transport, pressure and an action normalization for the trace. The same quantities predict regional information changes on the **specified** instruments. The [uniqueness test](stress_unique.md) checks how much freedom remains in the stress under these assumptions. This gives a finite counterpart of the conservation part of [G3](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293) on this guide. The [absolute calibration test](stress_scale.md) rules out one joint interpretation. The contact duration derivative has yet to be identified with a metric variation. The ticket factors implement the contraction algebra. They do not establish a moving frame, physical light speed, the transverse stresses, proper balls, fixed-volume stationarity or their common calibration. These remain necessary before using the gravity theorem to credit a pull or a bend.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.stress_balance"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_stress_balance"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/StressBalance.lean)
~~~
