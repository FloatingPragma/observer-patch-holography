"""Pair and optical comparisons on matched archived stocks, using original-start bins."""

from ..rest_reference.headline import EPS, HERE, HIST, phase_advance, read_panel, reading, signed, turn


def compare():
    archive, digest = reading(HERE / "counts.json.gz")
    print("Decoded count-bank SHA256", digest)
    for station, lab in enumerate(archive["labs"], start=1):
        oscillator = [complex(*map(signed, lab["oscillator"][str(t)])) for t in (0, 1)]
        osc_phase, osc_error = phase_advance(*oscillator)
        frequency = -osc_phase
        for port, stock in lab["sources"].items():
            native, converter = stock["moved_native_and_converter_control"]
            assert native[0] == 0 and sum(native) == sum(converter) == archive["shots"]
            probability = converter[0] / sum(converter)
            # This separate immediate read resolves the blank + one-quantum branch.
            lower = (frequency - osc_error) * max(0, probability - EPS / 2)
            upper = (frequency + osc_error) * min(1, probability + EPS / 2)
            print(f"Station {station} port {port} reference gain/start [{lower:.5f}, {upper:.5f}]")
            for history, (_, right, _) in HIST.items():
                advances = []
                error = osc_error
                for system in ("pair", "single"):
                    fringes = [read_panel(lab["panels"][f"{port}/{system}/erased/{history}/{k}"],
                                          system, "erased")[0] for k in (0, 64)]
                    advance, radius = phase_advance(*fringes)
                    advances.append(advance)
                    error += radius
                rate = turn(frequency + advances[0] - advances[1])
                assert abs(turn(rate - right)) <= error
                print(f"  {history:23s} {rate:.5f} +/- {error:.5f}")


if __name__ == "__main__":
    compare()
