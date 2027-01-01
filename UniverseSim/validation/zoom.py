"""The start of a run that follows one halo of the box of today.py closely.

All matter of the box takes part. The matter that ends in and around the halo begins as
light particles on a fine lattice. Around it lie layers of particles eight times heavier
each, out to a coarse lattice in the rest of the box, which only has to pull rightly.

  Sheet     plane waves of a periodic cube, and what they give at the points of a grid
  linear    size of the waves at the start, so that the run ends with those of today.py
  waves     the waves of the box as today.py draws them, and shorter ones for the fine
            lattices. Those are drawn for a smaller cube that repeats: a halo and all it is
            made of fit into one, and the longer waves come from the box itself
  Layers    which cells of each lattice are split into eight finer ones
  start     displacements and velocities to second order at the points of a lattice

Lattice number l has 2^l cells along the box. A particle begins at the middle of its cell.
validation/ramses/zoom.py hands the particles to RAMSES, validation/milky_way_check.py runs it.
"""
import math

import numpy as np
from scipy import fft, ndimage

from . import today as td

BOX = 8                                      # lattice of the box of today.py: 2^8 = 256 along a side
START = 99.0                                 # redshift
CUBE = 32                                    # shortest wave number of a band in its own cube
PAD = 2                                      # cells of each lattice around the next finer one
PAIRS = ((0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2))


# -- waves ------------------------------------------------------------------------------------
class Sheet:
    """Sum over plane waves c exp(i k (x - origin)) of a periodic cube.

    c : (n, n, n // 2 + 1) amplitudes of a real field, ordered as in numpy.fft.rfftn
    side : length of the cube [Mpc]
    """

    def __init__(self, c, side, origin=(0.0, 0.0, 0.0)):
        self.c, self.n, self.side, self.origin = c, len(c), side, origin
        self.unit = 2.0 * math.pi / side

    def modes(self, top):
        """Amplitudes and wave numbers of the waves with fewer than `top` periods in 160 Mpc
        along each axis."""
        most = min(self.n // 2 - 1, math.ceil(top * self.side / td.LENGTH) - 1)
        i = np.arange(-most, most + 1)
        return self.c[np.ix_(i, i, np.arange(most + 1))], i * self.unit, np.arange(most + 1) * self.unit

    def fields(self, factors, points, top):
        """Fields at points[0] x points[1] x points[2]. Each factor turns the wave numbers
        (kx, ky, kz, k^2) into what the density amplitudes are multiplied with."""
        c, k, kz = self.modes(top)
        square = k[:, None, None] ** 2 + k[None, :, None] ** 2 + kz[None, None, :] ** 2
        square[square == 0.0] = np.inf
        axis = [np.exp(1j * np.outer(p - o, q)) for p, o, q in zip(points, self.origin, (k, k, kz))]
        axis[2] *= np.where(kz == 0.0, 1.0, 2.0)                         # the other half of the waves
        for f in factors:
            a = (c * f(k[:, None, None], k[None, :, None], kz[None, None, :], square)) @ axis[2].T
            a = np.matmul(axis[1], a)
            shape = a.shape
            a = a.reshape(shape[0], -1)
            yield (axis[0].real @ a.real - axis[0].imag @ a.imag).reshape(-1, *shape[1:])


def _shift(i):
    return lambda *k: 1j * k[i] / k[3]


def _tide(i, j):
    return lambda *k: k[i] * k[j] / k[3]


class Growth:
    """Growing mode in flat space with matter and a cosmological constant alone, as in RAMSES."""

    def __init__(self, om):
        self.om = om
        x, w = np.polynomial.legendre.leggauss(64)
        self._x, self._w = 0.5 * (x + 1.0), 0.5 * w

    def E(self, a):
        return math.sqrt(self.om / a ** 3 + 1.0 - self.om)

    def D(self, a):
        # integral of da / (a E)^3 with a = y^(2/5), whose integrand is smooth at zero
        y = self._x * a ** 2.5
        b = y ** 0.4
        return self.E(a) * a ** 2.5 * float(np.sum(self._w * 0.4 * (self.om + (1.0 - self.om) * b ** 3) ** -1.5))

    def rate(self, a, h=1e-4):
        return math.log(self.D(a * math.exp(h)) / self.D(a * math.exp(-h))) / (2.0 * h)


def linear(bg, z=START, k=None):
    """(k [1/Mpc], power [Mpc^3]) of matter at z, for a run without radiation that shall end
    with the small waves of today.py: grown from z = 19 to today as there, then taken back
    to z at the pace of RAMSES."""
    k = np.geomspace(0.006, 200.0, 700) if k is None else k
    k, p, f = td.linear(k=k)
    grown = td.growth(np.array([1.0 / (1.0 + td.START), 1.0]), f, bg)[0][-1]
    slow = Growth(bg.Omega_b + bg.Omega_cdm)
    return k, p * (grown * slow.D(1.0 / (1.0 + z)) / slow.D(1.0)) ** 2


def _sized(c, side, table):
    n = len(c)
    i = td.numbers(n)
    k = 2.0 * math.pi / side * np.sqrt((i[0] ** 2 + i[1] ** 2 + i[2] ** 2).astype(float))
    k[0, 0, 0] = 1.0
    c = c * np.sqrt(np.exp(np.interp(np.log(k), np.log(table[0]), np.log(table[1]))) / side ** 3)
    c[0, 0, 0] = 0.0
    c[n // 2] = c[:, n // 2] = c[:, :, n // 2] = 0.0
    return c


def waves(table, level, seed=td.SEED, least=10.0, box=None):
    """Density waves for the lattices up to `level`: [sheet of the box, band for lattice 9, ...].

    The box holds the waves that its 256^3 particles can carry. The band of a finer lattice
    holds the ones that this lattice can carry and the coarser one cannot. least : side of
    the smallest cube [Mpc], larger than the region of the halo. box : the first sheet, if it
    is there from an earlier call"""
    out = [box or Sheet(_sized(td.Waves(seed, 2 ** BOX).c, td.LENGTH, table), td.LENGTH)]
    for l in range(BOX + 1, level + 1):
        low, many = 2 ** (l - 2), 1                                      # first new wave number; cubes along the box
        while low // (2 * many) >= CUBE and td.LENGTH / (2 * many) >= least:
            many *= 2
        n = 4 * low // many
        c = fft.rfftn(np.random.Generator(np.random.PCG64([seed, 2 ** l])).standard_normal((n,) * 3), workers=td.WORKERS)
        c /= n ** 1.5
        i = [np.abs(v) for v in td.numbers(n)]
        c[np.maximum(np.maximum(i[0], i[1]), i[2]) < low // many] = 0.0
        out.append(Sheet(_sized(c, td.LENGTH / many, table), td.LENGTH / many))
    return out


def second(first, centre, sides=None, box=None):
    """Second-order counterparts of the density waves: one sheet for each of `first`.

    The first holds what the waves of the box do with each other. The one of a band adds
    what its waves do with each other and with all longer ones, and what the longer ones make
    of waves that only this lattice can carry. That is worked out in a cube around `centre`.
    The longer waves do not repeat there, so the outer rim of the cube is not used.
    box : the first sheet of the result, if an earlier call has made it"""
    if box is None:
        n = first[0].n
        k = [first[0].unit * v.astype(float) for v in td.numbers(n)]
        k2 = k[0] ** 2 + k[1] ** 2 + k[2] ** 2
        k2[0, 0, 0] = np.inf
        here = n ** 3 * td._phase(n)
        box = Sheet(td._second(first[0].c * here, k, k2, n) / here, first[0].side)
    out = [box]
    for j, band in enumerate(first[1:], 1):
        side = band.side if sides is None else sides[j]
        n = int(round(2 ** (BOX + j) * side / td.LENGTH))
        m = 3 * n // 2                                                   # so that no product is mistaken for another wave
        origin = [c - 0.5 * side for c in centre]
        points = [o + (np.arange(m) + 0.5) * side / m for o in origin]
        all_, old = np.zeros((m,) * 3), np.zeros((m,) * 3)               # with the new waves, and without
        longer, both = [], []
        for pair in PAIRS:
            factor, top = [_tide(*pair)], 2 ** (BOX + j - 1)
            t = sum(next(q.fields(factor, points, top)) for q in first[:j])
            w = t + next(band.fields(factor, points, top))
            if pair[0] == pair[1]:
                longer.append(t)
                both.append(w)
            else:
                all_ -= w * w
                old -= t * t
        for a, b in ((0, 1), (0, 2), (1, 2)):
            all_ += both[a] * both[b]
            old += longer[a] * longer[b]
        del longer, both, t, w
        i = np.r_[0:n // 2, m - n // 2:m]
        part = np.ix_(i, i, np.arange(n // 2 + 1))
        c, d = (fft.rfftn(q, workers=td.WORKERS, overwrite_x=True)[part] for q in (all_, old))
        i = [np.abs(v) for v in td.numbers(n)]
        known = np.maximum(np.maximum(i[0], i[1]), i[2]) < n // 4        # these the coarser lattice has already
        c[known] -= d[known]
        c *= 3.0 / 7.0 / m ** 3 / np.exp(1j * math.pi / m * sum(td.numbers(n)))
        c[0, 0, 0] = 0.0
        c[n // 2] = c[:, n // 2] = c[:, :, n // 2] = 0.0
        out.append(Sheet(c, side, origin))
    return out


def start(first, later, level, points, a, pace):
    """(displacement [comoving Mpc], a v / H0 [Mpc]), each (3, points), of particles of the
    lattice `level` at the points of a grid. first, later : the sheets of waves() and
    second(). pace : Growth, for the speed of the waves at the scale factor a"""
    top, use = 2 ** (level - 1), max(1, level - BOX + 1)
    shape = tuple(len(p) for p in points)
    x, u = np.zeros((3,) + shape), np.zeros((3,) + shape)
    speed = a * a * pace.E(a) * pace.rate(a)
    for sheets, order in ((first[:use], 1), (later[:use], 2)):
        for sheet in sheets:
            for i, d in enumerate(sheet.fields([_shift(0), _shift(1), _shift(2)], points, top)):
                x[i] += d
                u[i] += order * speed * d
    return x, u


def particles(layers, begin):
    """(x, u, kind) of all particles in the moved box: comoving Mpc, a v / H0 [Mpc] and the
    lattice above the coarsest. begin(l) gives what start() does for the block of the lattice l"""
    x, u, kind = [], [], []
    for l in range(layers.low, layers.high + 1):
        here, (corner, _) = layers.begin(l), layers.frame[l]
        move, speed = begin(l)
        at = (np.array(np.nonzero(here)) + corner[:, None] + 0.5) * (td.LENGTH / 2 ** l)
        x.append((at + move[:, here]) % td.LENGTH)
        u.append(speed[:, here])
        kind.append(np.full(at.shape[1], l - layers.low, np.uint8))
    return np.concatenate(x, axis=1), np.concatenate(u, axis=1), np.concatenate(kind)


# -- the region ---------------------------------------------------------------------------------
class Layers:
    """Nested lattices around the cells that hold the matter of a halo.

    cells : (3, many) cells of the lattice `own` that shall be filled with particles of the
        lattice `high`, the finest. They may lie across the edge of the box
    low : lattice of the rest of the box
    also : {lattice: (cells, their lattice)} that shall get particles of at least that lattice

    shift : cells of the lattice `low` by which the box is moved, so that the region
        lies in its middle
    split[l] : (corner, mask) of the cells of the lattice l that are split, for l < high
    frame[l] : (corner, shape) of a block of cells of l that holds all of those that exist,
        with a rim of `rim` parents for a mesh that splits a few cells more
    """

    def __init__(self, cells, own, high, low=6, pad=PAD, rim=4, also=None):
        cells = np.asarray(cells)
        n = 2 ** own
        first = cells[:, :1]
        near = (cells - first + n // 2) % n - n // 2                     # without the jump at the edge of the box
        middle = first[:, 0] + (near.min(axis=1) + near.max(axis=1)) // 2
        coarse = 2 ** (own - low)
        self.low, self.high = low, high
        self.shift = np.floor_divide(middle, coarse) - 2 ** (low - 1)
        corner, mask = _block(near + first - self.shift[:, None] * coarse)
        more = {}
        for l, (c, lattice) in (also or {}).items():
            more[l] = _block((c - self.shift[:, None] * 2 ** (lattice - low)) % 2 ** lattice)
            for _ in range(lattice - l + 1):
                more[l] = _coarser(*more[l])
        # to the cells whose children are the finest lattice
        while own > high - 1:
            corner, mask = _coarser(corner, mask)
            own -= 1
        while own < high - 1:
            corner, mask = 2 * corner, mask.repeat(2, 0).repeat(2, 1).repeat(2, 2)
            own += 1
        self.split, self.frame = {high - 1: (corner, mask)}, {}
        for l in range(high - 2, low - 1, -1):
            corner, mask = _coarser(corner, mask)
            corner, mask = corner - pad, ndimage.binary_dilation(np.pad(mask, pad), np.ones((3,) * 3), pad)
            if l + 1 in more:
                corner, mask = _joined((corner, mask), more[l + 1])
            self.split[l] = corner, mask
        self.frame[low] = np.zeros(3, int), np.full(3, 2 ** low)
        for l in range(low + 1, high + 1):
            corner, mask = self.split[l - 1]
            lowest = np.maximum(corner - rim, 0)
            highest = np.minimum(corner + mask.shape + rim, 2 ** (l - 1))
            self.frame[l] = 2 * lowest, 2 * (highest - lowest)
            if np.any(corner < 0) or np.any(corner + mask.shape > 2 ** (l - 1)):
                raise ValueError("the layers do not fit into the box")

    def map(self, l):
        """Which cells of the block of the lattice l are split."""
        corner, shape = self.frame[l]
        out = np.zeros(shape, bool)
        if l < self.high:
            at, mask = self.split[l]
            out[tuple(slice(p, p + s) for p, s in zip(at - corner, mask.shape))] = mask
        return out

    def begin(self, l):
        """Which cells of the block of the lattice l hold a particle at the start: those that
        exist and are not split."""
        corner, shape = self.frame[l]
        out = np.ones(shape, bool)
        if l > self.low:
            out[:] = False
            at, mask = self.split[l - 1]
            out[tuple(slice(p, p + s) for p, s in zip(2 * at - corner, 2 * np.array(mask.shape)))] = (
                mask.repeat(2, 0).repeat(2, 1).repeat(2, 2))
        return out & ~self.map(l)

    def points(self, l):
        """Middles of the cells of the block, along the axes, in the box that is not moved [Mpc]."""
        corner, shape = self.frame[l]
        return [(c + s * 2 ** (l - self.low) + np.arange(m) + 0.5) * td.LENGTH / 2 ** l
                for c, s, m in zip(corner, self.shift, shape)]

    def particles(self):
        """Number of particles of each lattice."""
        out, exist = {}, 8 ** self.low
        for l in range(self.low, self.high + 1):
            gone = int(np.count_nonzero(self.split[l][1])) if l < self.high else 0
            out[l], exist = exist - gone, 8 * gone
        return out

    def centre(self):
        """Middle of the finest block in the box that is not moved [Mpc]."""
        return [float(0.5 * (p[0] + p[-1])) for p in self.points(self.high)]

    def extent(self, level=None):
        """Longest side of the region that gets particles of at least this lattice, the finest one if none is given [Mpc]."""
        l = (level or self.high) - 1
        return max(self.split[l][1].shape) * td.LENGTH / 2 ** l


def _block(at):
    """(corner, mask) of cells."""
    corner = at.min(axis=1)
    mask = np.zeros(at.max(axis=1) - corner + 1, bool)
    mask[tuple(at - corner[:, None])] = True
    return corner, mask


def _joined(a, b):
    """Cells that are in either of two blocks."""
    corner = np.minimum(a[0], b[0])
    mask = np.zeros(np.maximum(a[0] + a[1].shape, b[0] + b[1].shape) - corner, bool)
    for at, part in (a, b):
        mask[tuple(slice(p, p + s) for p, s in zip(at - corner, part.shape))] |= part
    return corner, mask


def _coarser(corner, mask):
    """Cells twice as wide that hold any of the given ones."""
    low = np.floor_divide(corner, 2)
    before = corner - 2 * low
    after = (before + mask.shape) % 2
    m = np.pad(mask, [(b, a) for b, a in zip(before, after)])
    return low, m.reshape(m.shape[0] // 2, 2, m.shape[1] // 2, 2, m.shape[2] // 2, 2).any(axis=(1, 3, 5))


def origin_cells(member, n=2 ** BOX):
    """Cells of the lattice of the box in which particles began, from their numbers."""
    return np.array(np.unravel_index(member, (n,) * 3))


def filled(cells, own, grow=1):
    """The cells with those around and between them: grown by `grow`, holes closed."""
    n = 2 ** own
    first = cells[:, :1]
    near = (cells - first + n // 2) % n - n // 2
    corner = near.min(axis=1) - grow - 2
    mask = np.zeros(near.max(axis=1) + grow + 3 - corner, bool)
    mask[tuple(near - corner[:, None])] = True
    if grow:
        mask = ndimage.binary_dilation(mask, np.ones((3,) * 3), grow)
    mask = ndimage.binary_fill_holes(ndimage.binary_closing(mask, np.ones((3,) * 3)) | mask)
    return (np.array(np.nonzero(mask)) + corner[:, None] + first) % n
