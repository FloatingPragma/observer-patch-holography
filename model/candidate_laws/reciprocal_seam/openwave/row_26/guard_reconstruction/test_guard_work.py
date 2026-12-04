from fractions import Fraction as Q

from model.candidate_laws.reciprocal_seam.openwave.row_26.guard_reconstruction import work


def test_spectral_law_all_words_and_independent_energy_forecasts():
    result = work.measure()
    assert work.matches(work.OUTPUT, result)
    for row in result["openings"]:
        # An extreme guard touches three of twelve bonds. On those bonds the
        # swapped stocks are orthogonal and the two parities are equiprobable.
        n = sum(row["opening"][i] != "1" for i in (3, 5))
        assert list(map(Q, row["bond_record_law"])) == [
            Q(11-3*n, 20), Q(9-2*n, 20), Q(n, 8), Q(n, 8)
        ]
    assert all(f["count_compatible"] for f in result["colour_predictions"])
    assert not result["ordinary_colour_forecast_on_held_energy"]["count_compatible"]


def test_extremal_priors_preserve_the_entire_joint_guard_record():
    data = work.load_json(work.OUTPUT)
    book = work.load_json(work.SURVEY)
    ordinary = {tuple(w["opening"]): Q(w["ordinary_weight"], 132)
                for w in book["conditional_words"]}
    indexes = [book["owners"].index(g) for g in (work.GUARD, work.PRIVATE)]

    def marginal(weights):
        joint = work.Counter()
        for word, probability in weights.items():
            joint[tuple(word[i] for i in indexes)] += probability
        return joint

    for end in data["sharp_agreement_bounds_at_ordinary_joint_guard_law"]:
        weights = {tuple(map(int, key)): Q(p) for key, p in end["word_probabilities"].items()}
        assert marginal(ordinary) == marginal(weights)
        assert sum(p for word, p in weights.items() if word[0] == word[2]) == Q(end["agreement"])
