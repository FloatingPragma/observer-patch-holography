"""On the unmodified Hinge Ratio launch a steady disk loses its contrast."""

from itertools import product
from ..hinge.packet_clock.field import unfold
from ..hinge.screen import Screen
from . import steady


def test_first_balance():
    sizes = [12, 22, 34]
    assert [
        (i, js) for i in sizes for js in product(sizes, repeat=3) if 3 * i == sum(js)
    ] == [(n, (n, n, n)) for n in sizes]
    screen = Screen(3)
    disk = list(unfold(screen, 63, 6))
    assert (len(disk), len(set(screen.homes[disk].flat))) == (64, 48)


def test_second_balance():
    assert steady.obstruction() == (
        [280, 92, 82],
        list(range(8, 16)),
        [1, 2, 16, 17, 22, 23, 27, 30],
    )
