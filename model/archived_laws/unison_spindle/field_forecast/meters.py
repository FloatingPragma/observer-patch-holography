"""Separate static placement, earlier records and the two later impulse meters."""

from dataclasses import dataclass

import numpy as np

from ...chime import memory, sphere
from ...unison_loom import reader
from ..two_readings import allocation, response

HOMES = np.array([0, 12, 14, 18, 35, 51, 65])
BASIS = np.array([[1., 1.], [-1., 1.], [0., -2.]])/np.sqrt([2, 6])
WIDTH = 4


@dataclass(frozen=True)
class Chart:
    turn: np.ndarray
    sides: np.ndarray
    signs: np.ndarray
    select: np.ndarray
    force: np.ndarray
    maps: np.ndarray

    @classmethod
    def from_report(cls, info):
        if info['level'] != 2:
            raise ValueError('only the Level 2 layout is calibrated')
        grid = reader.layout(info)
        turn = response.circuits(grid).turn.sign().toarray()
        sides = memory.chart(info)[2][HOMES]
        signs = np.where(grid.pair[sides, 0] == HOMES[:, None], 1., -1.)
        select = np.eye(len(grid.port))[sides]*signs[:, :, None]
        force = -2*(select@turn.T)/abs(turn).sum(axis=1)
        incident = np.any(force != 0, axis=1)
        if (incident[1:] & incident[0]).any():
            raise ValueError('source and receiver share a loop')
        maps = force[0]@(-turn@turn.T)@force[1:].transpose(0, 2, 1)
        return cls(turn, sides, signs, select, force, maps)


@dataclass(frozen=True)
class Meters:
    close: np.ndarray
    opening: np.ndarray
    impulse: np.ndarray
    gain: np.ndarray
    quiet: np.ndarray

    @classmethod
    def read(cls, info, tape, chart):
        # The appointment slots, unlike the sides, depend on this booking.
        grid = reader.layout(info)
        gain = allocation.appointments(info, tape, grid)[-1]
        codes = sphere._codes(info).reshape(grid.n, -1, 3)[HOMES].transpose(1, 0, 2).astype(int)
        slots = grid.slot[chart.sides, (chart.signs < 0).astype(int)]
        words = np.take_along_axis(codes, slots[None], axis=2)
        local_gain = words//3 % 3-words//27
        np.testing.assert_array_equal(local_gain, gain[:, chart.sides]*chart.signs)
        quiet = (codes == 40).all(axis=2)
        close = tape['close'][:, chart.sides]*chart.signs
        opening = ((tape['lo']+tape['hi'])/2)[:, chart.sides]*chart.signs
        faces = np.asarray(info['faces'])[HOMES]
        corner = tape['rate'][:, faces, 1::2]@np.array([.4, -.6])
        local_map = np.take_along_axis(chart.force, faces[:, None, :], axis=2)
        impulse = np.einsum('thc,hic->thi', corner, local_map)
        return cls(close, opening, impulse, local_gain, quiet)

    def history(self, starts, homes, name):
        return getattr(self, name)[starts[:, None]+np.arange(-WIDTH, 0)][:, :, homes]


def local(close, between):
    """The original three-side rule at home 0, including its constant component."""
    if close.shape[-2:] != (4, 3) or between.shape != close.shape[:-2]+(3, 3):
        raise ValueError('need four closing readings and the last three transfers')
    return -(close.sum(axis=-2)+np.array([1., 2., 3.])@between)/256


def outgoing(close, opening, impulse, gain):
    """One sender, four earlier local reports. No receiver data or future transfers."""
    if close.shape[-2:] != (4, 3) or any(
            x.shape != close.shape for x in (opening, impulse, gain)):
        raise ValueError('need one four-report local history per prediction')
    return (-close[..., :3, :].sum(axis=-2)/48-opening[..., 1:, :].sum(axis=-2)/96
            +(impulse[..., 3, :]-impulse[..., 0, :])/24-gain.sum(axis=-2)/6)


@dataclass(frozen=True)
class Forecast:
    here: np.ndarray
    send: np.ndarray

    @classmethod
    def prepare(cls, meters, starts):
        if np.any(starts < WIDTH):
            raise ValueError('incomplete history')

        def previous(name):
            # Each last pair of axes is a local four-report, three-side packet.
            return meters.history(starts, slice(None), name).swapaxes(1, 2)

        c, o, a, f = map(previous, ('close', 'opening', 'impulse', 'gain'))
        return cls(local(c[:, 0], f[:, 0, 1:]), outgoing(c, o, a, f))


@dataclass(frozen=True)
class Panel:
    meters: Meters
    forecast: Forecast
    start: np.ndarray
    ordinal: np.ndarray
    length: np.ndarray

    @classmethod
    def collect(cls, runs):
        sizes = np.array([len(run.close) for run in runs])
        data = Meters(*(np.concatenate([getattr(run, k) for run in runs])
                        for k in Meters.__dataclass_fields__))
        index = np.arange(sizes.sum())
        ordinal = index-np.repeat(sizes.cumsum()-sizes, sizes)
        length = np.repeat(sizes, sizes)
        # Reconstruct every available forecast, even when no answer follows.
        rows = np.flatnonzero(ordinal >= WIDTH-1)+1
        future = Forecast.prepare(data, rows)
        keep = ordinal[rows-1]+WIDTH+1 < length[rows-1]
        starts = rows[keep]
        return cls(data, Forecast(future.here[keep], future.send[keep]),
                   starts, ordinal[starts], length[starts])

    def quiet(self, targets):
        next_rows = self.start[:, None]+np.arange(WIDTH)
        return self.meters.quiet[next_rows][:, :, targets].all(axis=(1, 2))

    def remove_history(self, u, targets):
        """Remove fixed linear contributions in the score after delivery."""
        f = self.meters.history(self.start, slice(None), 'gain')
        c = self.meters.history(self.start, targets, 'close')
        n = len(self.start)
        if not n:
            return u, 0
        x = np.column_stack((np.ones(n), f.reshape(n, -1), c.reshape(n, -1)))
        coef, _, rank, _ = np.linalg.lstsq(x, u, rcond=1.e-10)
        return u-x@coef, int(rank)
