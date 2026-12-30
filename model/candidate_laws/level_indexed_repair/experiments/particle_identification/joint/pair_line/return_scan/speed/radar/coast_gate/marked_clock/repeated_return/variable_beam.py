"""Check the shell identities and 4096-return recoil bounds for variable beam energy."""

from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def reflected(target_mass, beam_mass, plus, minus, incident_plus):
    # plus*minus is the squared transverse mass of the target before collision.
    total_plus = plus + incident_plus
    total_minus = minus + beam_mass**2 / incident_plus
    outgoing_plus = total_plus * beam_mass**2 / (total_minus * incident_plus)
    outgoing_minus = beam_mass**2 / outgoing_plus
    after_plus = total_plus - outgoing_plus
    after_minus = total_minus - outgoing_minus
    assert after_plus * after_minus == plus * minus >= target_mass**2
    assert after_plus > 0 and after_minus > 0
    if outgoing_plus < beam_mass:
        assert incident_plus * (minus - beam_mass) > beam_mass * (plus - beam_mass)
        assert minus > beam_mass
        if minus <= target_mass and beam_mass < target_mass:
            middle = (minus - beam_mass) * plus / (plus - beam_mass)
            bound = (
                (minus - beam_mass)
                * target_mass**2
                / (target_mass**2 - beam_mass * minus)
            )
            assert after_minus < middle <= bound
            before_h = (target_mass - minus) / (target_mass + minus)
            after_h = (target_mass - after_minus) / (target_mass + after_minus)
            assert after_h > before_h * (target_mass + beam_mass) / (
                target_mass - beam_mass
            )
        return True
    return False


def main():
    # Check the measured cycle count and original orientation in the deposited books.
    lepton = run_path(str(HERE / "lepton_comparison/read.py"))
    lepton["main"]()
    with localcontext() as ctx:
        ctx.prec = 65
        for name, ratio, uncertainty, limit in (
            ("electron on muon", "206.7682827", "0.0000046", "1.256e-17"),
            ("electron on tau", "3477.23", "0.23", "0.18804"),
            ("muon on tau", "16.8170", "0.0011", "3.522e-212"),
        ):
            r = Decimal(ratio)
            t = ((r - 1) / (r + 1)) ** 4095
            speed_ceiling = 2 * t / (1 + t * t)
            assert speed_ceiling < Decimal(limit)
            high = r + 10 * Decimal(uncertainty)
            upper_h = ((high - 1) / (high + 1)) ** 4095
            assert 2 * upper_h / (1 + upper_h**2) < Decimal("0.189")
            print(
                f"{name}: first recoil speed strictly below {speed_ceiling:.6g} c at central masses"
            )
    # Exact controls span a forward scatter, a stationary output and a true reverse.
    m, M = Fraction(1), Fraction(3)
    for P, V in ((M, M), (Fraction(9, 2), Fraction(2)), (Fraction(6), Fraction(2))):
        threshold = m * (P - m) / (V - m)
        assert reflected(M, m, P, V, threshold + 1)
        assert not reflected(M, m, P, V, threshold)
        if threshold > m:
            assert not reflected(M, m, P, V, (threshold + m) / 2)
    assert not reflected(m, m, m, m, Fraction(3))


if __name__ == "__main__":
    assert __debug__
    main()
