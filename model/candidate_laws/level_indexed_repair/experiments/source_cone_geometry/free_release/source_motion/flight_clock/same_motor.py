"""Compare a free excursion and an independently funded echo on T's same motor."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FLIGHT = run_path(str(HERE / "read.py"))
REVERSE = run_path(str(HERE.parents[1] / "clock_ruler/local_phases/reversed/read.py"))


def endpoints(book, roster, motor):
    clock, sequence = 0, []
    for index, word in enumerate(bytes.fromhex(book)):
        op = word % 8
        who = roster["doors"][op] if op < 3 else roster["incoming"][op - 3]
        if op >= 3 and who == motor:
            clock += 1
        else:
            sequence.append((op < 3, who, clock, index))
    return sequence, clock


def main():
    flights = FLIGHT["MOTION"]["load"](HERE / "books.json.gz")
    reverse = REVERSE["READ"]["load"](REVERSE["HERE"] / "books.json.gz")
    for width, panel in reverse.items():
        setup = panel["trials"]["C3"]["continuation"]
        instrument = setup["series"]["T1"]
        t, h, m = instrument["r"], setup["h"], instrument["mr"]
        flight = flights["C3"][str(t)]
        assert flight["motor"] == m
        assert (t % 1000000, h % 1000000, m % 1000000) == (788043, 788046, 788132)
        chart = panel["roster"][str(t)]
        natural = flight["cleared"]
        assert natural["priority"][str(t)] == chart["incoming"]
        flight_book = natural["pages"][str(t)]
        echo_shot = instrument["shots"]["both"]["end"]
        echo_book = echo_shot["words"][str(t)]
        science, final_tick = endpoints(flight_book, chart, m)
        launch, arrival, reissue, *rest = science
        assert not rest and final_tick == 10
        assert (launch[0], arrival[0], reissue[0]) == (True, False, True)
        assert launch[1] == arrival[1] and reissue[1] == h
        assert (launch[2:], arrival[2], reissue[2]) == ((1, 1), 4, 5)
        echo, last_tick = endpoints(echo_book, chart, m)
        send = next(e for e in echo if e[:2] == (True, h))
        heard = next(e for e in echo if e[:2] == (False, h) and e[3] > send[3])
        assert (
            echo[0] == launch
            and send[3] == 2
            and echo_book[:4] == flight_book[:4] == "0500"
        )
        assert (send[2], heard[2]) == (1, 2) and last_tick >= 3

        # Strictly between known adjacent ticks on T. A single *uniform* T
        # period as a standard gives the marginal duration brackets below.
        def bracket(first, last):
            delta = last[2] - first[2]
            return max(0, delta - 1), delta + 1

        assert bracket(launch, arrival) == (2, 4)
        assert bracket(launch, reissue) == (3, 5)
        assert bracket(send, heard) == (0, 2)
        print(
            width, "free return (2,4), reissue (3,5), H echo (0,2), in T motor periods"
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
