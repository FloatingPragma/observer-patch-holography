"""Rebuild both six-hop arms and compare every outcome with the source receipt."""

import json
from pathlib import Path

from cube import exchange


def main():
    source = json.loads(Path(__file__).with_name("exchange.json").read_bytes())
    stock = source["physical_exchange_on_heralded_beta_stock"]
    assert stock["both_arms_use_each_addressed_bond_twice"]
    assert [row["native_signed_charge"] for row in stock["results_by_sign"]] == [6, -6]
    assert not stock["autonomous_interacting_exchange_executed"]
    for reference in stock["results_by_sign"]:
        sign = reference["native_signed_charge"] // 6
        result = json.loads(json.dumps(exchange(sign)))
        assert result == reference
        native = result["native_bright_dark"]["equal_sharp_spins"]
        unsigned = result["unsigned_control_bright_dark"]["equal_sharp_spins"]
        print(
            f"Material sign {sign:+}, equal-spin bright/dark {native}, unsigned control {unsigned}"
        )


if __name__ == "__main__":
    main()
