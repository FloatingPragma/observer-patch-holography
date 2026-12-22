"""Stock and clock dependence on the previously exposed Row 9 guide family."""

from math import pi, sqrt

import numpy as np

import instrument as native


STOCKS = ("connected_bath_with_first_link_cut", "isolated_exchange_product")
EXPOSED_LENGTHS = (23, 45)
EXPOSED_HOLDS = (4, 9)


def product_preparation(source):
    """One directly prepared X+ per dimer using addressed native pulses."""
    duration, wait = native.calendar.pin_for_phase(pi / 2)
    _, _, programmed = native.calendar.local_echo(duration)
    phase_on_double = programmed[3, 3] / programmed[2, 2]
    forbidden = set(source.rails) | set(source.pins)
    notes = []
    for j, (a, b) in enumerate(zip(source.rails[::2], source.rails[1::2], strict=True)):
        left, right = source.degrees[2 * j : 2 * j + 2]
        assert left == right
        if left == 5:
            touch, witness = a, None
            phase = np.exp(-1j * native.calendar.REFERENCE * (3 * pi / 64))
        else:
            pairs = [
                (port, p)
                for port in (a, b)
                for p in source.board.neighbours[port]
                if p not in forbidden and source.board.degree[p] == 5
            ]
            if not pairs:
                raise ValueError(f"No separate local phase reference for dimer {j}")
            touch, witness = min(pairs)
            phase = phase_on_double
        index = 0 if touch == a else 1
        exchange = native.verify.native_layer((left, right), 0, pi / 2)[
            np.ix_((2, 1), (2, 1))
        ]
        starting = exchange[:, index]
        starting[index] *= phase
        result = abs(np.sum(starting) / sqrt(2)) ** 2
        assert abs(result - 1) < 2e-13
        notes.append(
            {
                "physical_dimer": (a, b),
                "phase_rail": touch,
                "returned_pin": witness,
                "verified_exchange_plus": float(result),
            }
        )
    return notes


def clock_pool(source, width, tag, threshold):
    # A common read of all four Fourier registers defines mutually exclusive
    # diagonal outcomes (j,j,j,j). Selection of j depends only on the isolated
    # parent's cutoff and the fixed temporal step.
    uniform_spacing = 2 * pi / native.PHASE_REFERENCE_LABELS
    grid_tags = [
        j * uniform_spacing
        for j in range(1, int(threshold / uniform_spacing) + 1)
        if j * uniform_spacing < threshold
    ]
    return {
        "antecedent_label": [source.mount(width, tag, threshold)],
        "all_positive_diagonal_fourier_bins_below_parent_threshold": [
            source.mount(width, label, threshold) for label in grid_tags
        ],
    }


def held_read(conditions, receivers, arm, periods, stock):
    state0, state, parities = conditions
    this = receivers[0]
    results = {}
    for read, p in (("lower_parent", 1), ("omitted_parent", None)):
        weight, measured = native.far.read_exchange(state, 0, p)
        raw = np.stack([r.observe(measured, weight, parities) for r in receivers])
        # Refusals for different equal-label selections overlap. Every
        # affirmative label outcome is disjoint on the four Fourier registers.
        passed_by_sign = raw[:, :, :2].sum(axis=0)
        all_by_sign = raw[0].sum(axis=1)
        r = np.zeros((3, 3))
        r[:, :2], r[:, 2] = passed_by_sign, all_by_sign - passed_by_sign.sum(axis=1)
        assert min(r.flatten()) > -2e-11
        np.testing.assert_allclose(r.sum(), weight, atol=2e-11, rtol=0)
        accepted = max(0.0, float(r[1, 0]))
        bright = np.linalg.norm([r.bright for r in receivers])
        pad = sqrt(weight) * (bright + 1 - this.source.cfg.survival)
        pad += this.allowance(native.ARM[arm][1], periods, stock)
        results[read] = {
            "included_frequency_labels": [v.label for v in receivers],
            "clock_and_vacuum_per_original_start_by_label": raw[:, :, :2].tolist(),
            "merged_charge_clock_and_vacuum_bank": r.tolist(),
            "preopening_lower_and_upper": [
                max(0, sqrt(accepted) - pad) ** 2,
                min(1, (sqrt(accepted) + pad) ** 2),
            ],
            "brightness_operator_amplitude_upper": float(bright),
        }
    return {
        "readings": results,
        "fixed_dimer_distal_exchange_plus_before_and_after": [
            float((1 + c[-2, -1]) / 2) for c in (state0, state)
        ],
    }


def run(lengths=EXPOSED_LENGTHS):
    assert set(lengths) <= set(EXPOSED_LENGTHS)
    panels = {}
    for n in lengths:
        source = native.ShortSource(n, 1, native.geometry(n))
        stock_setup = product_preparation(source)
        label, threshold = native.antecedent_phase(n), 0.1 * source.parent_phase
        receivers = {w: clock_pool(source, w, label, threshold) for w in (2, 3)}
        rows = {}
        for hold in EXPOSED_HOLDS:
            periods = hold * n
            groups = {}
            for stock in STOCKS:
                modes = {}
                for arm, (kind, cut) in native.ARM.items():
                    modes[arm] = native.source_law(
                        source.guide,
                        source.bath,
                        source.prepared_bath,
                        stock,
                        kind,
                        cut,
                        periods,
                        source.pulse["packet_site"],
                    )
                pairs = {}
                for width, settings in receivers.items():
                    panel = {}
                    for named_clock, members in settings.items():
                        arms = {
                            arm: held_read(mode, members, arm, periods, stock)
                            for arm, mode in modes.items()
                        }
                        final = {}
                        for read in ("lower_parent", "omitted_parent"):
                            p = {
                                arm: v["readings"][read]["preopening_lower_and_upper"]
                                for arm, v in arms.items()
                            }
                            final[read] = p["excited_parent"][0] - max(
                                p["cold_parent"][1], p["cut_restored_at_detector"][1]
                            )
                        panel[named_clock] = {"arms": arms, "lower_excesses": final}
                    pairs[str(width)] = panel
                groups[stock] = pairs
            rows[str(hold)] = groups
        panels[str(n)] = {
            "addressed_alternate_product_stock_preparation": stock_setup,
            "comparison_holds": rows,
        }
    return {
        "scope": "Computed retrospective development comparisons on exposed 23/45 guides and 4n/9n holds",
        "stock_options": STOCKS,
        "panels": panels,
    }


def summary(data):
    for n, panel in data["panels"].items():
        for hold, stocks in panel["comparison_holds"].items():
            for stock, widths in stocks.items():
                for clock in widths["2"]:
                    bounds = [
                        r[clock]["lower_excesses"]["lower_parent"]
                        for r in widths.values()
                    ]
                    print(
                        f"{n} dimers, {hold}n, {stock}, {clock}: {bounds[0]:+.8g} / {bounds[1]:+.8g}"
                    )
