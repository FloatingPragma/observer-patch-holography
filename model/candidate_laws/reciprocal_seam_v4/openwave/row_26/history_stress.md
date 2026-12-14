# How little does observer 291 have to record?

**One holder can reconstruct both the conserved score and the end pressure from three ordinary colour readings.** The same launches include two with identical probabilities for every complete colour configuration, at every undisturbed count. Reading every colour when the experiment starts erases the distinction permanently on that copy.

[Protocol](history_stress.py) · [All 27 histories](history_stress.json) · [Exact tests](test_history_stress.py) · [Preparations](score_clock.md) · [Local pressure](stress_balance.md)

## 2a · Read one colour at release, one count and three counts

Use the same Level 4 release on 291–290–481–483–480. The manifest hash, links and visit order are in the receipt. Restrict to the span of the [three preparations U, X and Y](score_clock.md), including arbitrary coherent combinations and mixtures. The first visit pairs 291 with 290. All five count continuing records including waits. The supplied measurement is an ordinary projective colour comparison in the common preparation basis. It distinguishes only the reported colour.

On each launch let **only 291** record its colour at counts 0, 1 and 3. Record the three outcomes on the same copy. Nothing is resolved at the other stations. In this table 0 denotes the colour present three times, and 1 and 2 the two other colours. Count a word and its version with 1 and 2 interchanged together. Count 000 once. Use all launches as the denominator.

| Launch | a = 000 | b = 001 | c = 100 | d = 110 | Q | End pressure |
|---|---:|---:|---:|---:|---:|---:|
| U | .4000 | .0500 | .1000 | .0750 | 0 | 0 |
| X | .2375 | .1625 | .1375 | .0875 | 7 | .6 |
| Y | .4125 | .0875 | .0625 | .0875 | 6 | .4 |
| Z | .3375 | .1125 | .0875 | .0875 | 6.5 | .5 |

The four frequencies predict the untouched comparison on other copies. In [longitudinal sign units](stress_balance.md),

    Q = 3 − 10a + 65b − 75c + 70d,
    contact trace = 4(−1 + 10b − 10c + 20d),
    end pressure = (Q − contact trace)/5.

For absolute error ε on each bin the Q error is at most 220ε and the pressure error at most 16ε by combining coefficients before taking absolute values. At ε=.001 both readings distinguish X from Y. No finite sample precision is claimed. Pressure is the mean momentum current over the two visits. It predicts the odd rate at the far end by the [stationary comparison](lapse_action.md).

## Why these readings suffice

Use the unnormalized columns U, X, Y of the [integer construction](score_clock.py). For each word of all three reports, project those columns onto the reported colour at the first holder at each stop, multiplying by the intervening undisturbed turns. Form the Gram matrix of the three resulting columns. This gives the probability effect on that span. The [integer check](test_history_stress.py) clears all denominators by multiplying each of the three layers by four. Substitution of the four combined effects into the Q formula gives the matrix with first row and column zero and remaining block ten times [[7,1],[1,6]]. The trace formula gives diag(0,40,40). These are exactly the two independent [untouched operators](test_score_clock.py) on columns of squared norms 20,10,10. The weights were derived on this subspace. The independent check includes nonzero complex phases and a separate full-colour replay.

Within a restricted class this is the earliest possible last count. Pick one holder, one fixed subset of counts 0 through 2, and the same colour measurement each time. In all 35 choices the Q matrix increases the real rank of the list of complete history effects. Therefore a Hermitian perturbation orthogonal to those effects changes Q. Its trace in normalized coordinates is zero since the effects sum to identity. Adding and subtracting sufficiently small multiples to the uniform mixture on this span gives positive preparations with identical histories and different Q. This also excludes a nonlinear decoder on all mixtures in this class. Other measurement bases, multiple settings, adaptive schedules and joint stations are outside that minimum.

## Why a complete colour record can lose the signal

Take Z = (X+iY)/√20 and compare with U/√20 using the original unnormalized columns. The supports of X and Y partition the twenty placements. All twenty amplitudes have equal magnitude on both normalized launches. Each layer fixes U and acts by −i on X and Y. Thus starting the first measurement later leaves the same uniform placement probabilities. Reading the full word projects both onto the very same placement conditional on its outcome. Any later protocol depending only on that record and common apparatus has the same conditional probabilities on both. This includes repeated complete snapshots of any length. Even reading four colours first determines the fifth on this inventory.

In contrast, the first reading at 291 leaves the other alternatives unresolved. The different subsequent probabilities give the table. The effect is a prediction for a prepared follow-up. The measurement of 291's own history does not make Q the entropy of the history, or determine the proper size of a region. The [strength test](stress_scale.md) separately constrains such an identification.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.history_stress"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_history_stress"
~~~
