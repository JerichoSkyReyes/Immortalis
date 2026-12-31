"""The simulated universe run on to the present, under gravity alone.

The volumes of cosmic.py stop at z = 2 and hold only waves longer than 20 comoving
Mpc, so that the band of the comparison with RAMSES stays resolved. Here the same box
(160 comoving Mpc, the same long waves) also gets the shorter waves down to the spacing
of its particles, and goes on until a = 1.

  Waves     the random numbers of the box as amplitudes of plane waves. Those longer
            than 20 Mpc are the ones that twofluid.fields draws for the seed, so any
            number of particles starts from the same universe
  linear    power and growth of matter without neutrinos from CAMB at the start
  start     positions and velocities to second order, products on a finer grid so that
            no wave is mistaken for another
  Force     gravity on a mesh, with the kernels of immortalis/accelerate.cpp or NumPy
  run       kicks and drifts in equal steps of ln a between the epochs of the output
  growth    how the same gravity lets a small wave grow
  Bands     spectrum of the matter, corrected for the smoothing of the mesh

Dark matter and gas fall together as one kind of particle: gas pressure matters only in
places smaller than the mesh. Radiation, neutrinos and dark energy enter the expansion.
validation/today_check.py runs it and compares it.
"""
import math

import numpy as np
from scipy import fft

from immortalis.cosmology import Background
from immortalis.particles import _integral, _stencil, counts

LENGTH, SEED, START = 160.0, 42, 19.0
OLD, CUT = 32, 8                             # base grid and first missing wave of the old box
STEP = 0.02                                  # longest step in ln a
WORKERS = 4


# -- the start -----------------------------------------------------------------------------
def numbers(n):
    """Whole wave numbers of a real transform along the three axes."""
    i = np.rint(np.fft.fftfreq(n) * n).astype(int)
    return i[:, None, None], i[None, :, None], np.arange(n // 2 + 1)[None, None, :]


def _phase(n, at=0.5):
    """exp(i k x) at the first sample of a grid of n^3 points, `at` of their distance."""
    return np.exp(2j * math.pi * at / n * sum(numbers(n)))


class Waves:
    """Amplitudes of unit variance for the waves of a box.

    n : waves along each side that get random numbers
    fixed : all amplitudes at their mean instead of drawn, to lower the chance in one box
    sign : -1 turns crests into troughs
    whole : without the long waves of the old box if False
    """

    def __init__(self, seed=SEED, n=256, *, fixed=False, sign=1, whole=True):
        c = fft.rfftn(np.random.Generator(np.random.PCG64([seed, n])).standard_normal((n,) * 3), workers=WORKERS)
        c /= n ** 1.5 * _phase(n)
        if whole:
            old = np.fft.rfftn(np.random.Generator(np.random.PCG64(seed)).standard_normal((OLD,) * 3))
            old /= OLD ** 1.5 * _phase(OLD)
            i = np.arange(-CUT + 1, CUT)
            keep = (i[:, None, None] ** 2 + i[None, :, None] ** 2 + np.arange(CUT)[None, None, :] ** 2) < CUT ** 2
            part = np.ix_(i, i, np.arange(CUT))
            c[part] = np.where(keep, old[part], c[part])
        if fixed:
            c /= np.maximum(np.abs(c), 1e-30)
        self.c, self.n = sign * c, n

    def on(self, n, at=0.5):
        """The same waves on n^3 samples, without those that n cannot hold."""
        if n > self.n:
            raise ValueError("no random numbers for waves that short")
        i = np.r_[0:n // 2, self.n - n // 2:self.n]
        c = self.c[np.ix_(i, i, np.arange(n // 2 + 1))] * n ** 1.5 * _phase(n, at)
        c[n // 2] = c[:, n // 2] = c[:, :, n // 2] = 0.0
        return c


def linear(z=START, k=None):
    """(k [1/Mpc], power [Mpc^3], growth rate) of matter without neutrinos."""
    from immortalis.components import transfer_table
    k = np.geomspace(0.006, 12.0, 400) if k is None else k
    t = transfer_table(k, epochs=(z,))
    return k, t["delta_nonu"][0], t["delta_nonu_growth"][0]


def start(waves, table, n, length=LENGTH, z=START, bg=None, mesh=None):
    """(positions [comoving Mpc], a v / H0 [Mpc]) of n^3 particles at z.

    mesh : nodes along each side of the mesh that will move them. The lattice of the
        particles is laid so that they begin halfway between nodes. On a node the
        cloud-in-cell weights have a kink: with twice as many nodes as particles and
        the lattice on them, the first forces are 4% off, halfway between them 0.2%.
    """
    at = 0.5 if mesh is None else 0.5 * n / mesh
    bg = bg or Background()
    a, unit = 1.0 / (1.0 + z), 2.0 * math.pi / length
    k = [unit * v.astype(float) for v in numbers(n)]
    k2 = k[0] ** 2 + k[1] ** 2 + k[2] ** 2
    k2[0, 0, 0] = np.inf
    ln, (kt, p, f) = 0.5 * np.log(k2), table
    ln[0, 0, 0] = 0.0
    # a grid of n^3 samples of a field with power P has <|d|^2> = n^6 P / V, noise n^3
    d = waves.on(n, at) * np.sqrt(np.exp(np.interp(ln, np.log(kt), np.log(p))) * (n / length) ** 3)
    d[0, 0, 0] = 0.0
    rate = np.interp(ln, np.log(kt), f)
    mean_rate = float(np.sum(rate * np.abs(d) ** 2) / np.sum(np.abs(d) ** 2))
    second = _second(d, k, k2, n)
    back = lambda c: fft.irfftn(c, s=(n,) * 3, workers=WORKERS)
    grid = (np.arange(n) + at) * (length / n)
    x, u = np.empty((3, n ** 3)), np.empty((3, n ** 3))
    for i in range(3):
        one, two = 1j * k[i] / k2 * d, 1j * k[i] / k2 * second
        q = grid.reshape([n if j == i else 1 for j in range(3)])
        x[i] = ((q + back(one + two)) % length).ravel()
        u[i] = a * a * bg.E(a) * back(rate * one + 2.0 * mean_rate * two).ravel()
    return x, u


def _second(d, k, k2, n):
    """The second-order counterpart of the density waves d (lpt.quadratic), with
    products on a grid of 3/2 the size."""
    m = 3 * n // 2
    i = np.r_[0:n // 2, m - n // 2:m]
    where = np.ix_(i, i, np.arange(n // 2 + 1))

    def wide(c):
        big = np.zeros((m, m, m // 2 + 1), complex)
        big[where] = c * (m / n) ** 3
        return fft.irfftn(big, s=(m,) * 3, workers=WORKERS, overwrite_x=True)
    own = [wide(k[a] * k[a] / k2 * d) for a in range(3)]
    s = own[0] * own[1] + own[0] * own[2] + own[1] * own[2]
    del own
    for a, b in ((0, 1), (0, 2), (1, 2)):
        s -= wide(k[a] * k[b] / k2 * d) ** 2
    c = fft.rfftn(s, workers=WORKERS, overwrite_x=True)[where] * (n / m) ** 3 * (3.0 / 7.0)
    c[0, 0, 0] = 0.0
    c[n // 2] = c[:, n // 2] = c[:, :, n // 2] = 0.0
    return c


# -- gravity -------------------------------------------------------------------------------
class Force:
    """Minus the gradient of the inverse Laplacian of the density contrast [Mpc].

    Weights and Laplacian are those of particles.Mesh; the gradient is the difference of
    four neighbours, (8 sin kh - sin 2kh) / 6h, where that has the exact ik. The exact one
    jumps to zero at the shortest wave of the mesh. With twice as many nodes as particles
    along a side, the lattice of the particles is that wave, and every long wave gets 3%
    too much force until the lattice has dissolved. With one node per particle, as in the
    volumes to z = 2, the two agree. kernels is immortalis.native.Kernels or None. With
    bands every call with measure=True leaves the spectrum in .power."""

    def __init__(self, n, length=LENGTH, kernels=None, bands=None):
        self.n, self.length, self.kernels, self.bands, self.power = n, length, kernels, bands, None
        q = 2.0 * math.pi * np.fft.fftfreq(n)
        self.k2 = (n / length) ** 2 * (q[:, None, None] ** 2 + q[None, :, None] ** 2 + q[None, None, :n // 2 + 1] ** 2)
        self.k2[0, 0, 0] = np.inf
        q = (8.0 * np.sin(q) - np.sin(2.0 * q)) / 6.0 * (n / length)
        q[n // 2] = 0.0
        self.k = q[:, None, None], q[None, :, None], q[None, None, :n // 2 + 1]

    def __call__(self, x, measure=False):
        """(force, sum of |d_k|^2 / k^2 for the potential energy)"""
        n, count = self.n, x.shape[1]
        d = density(x, n, self.length, self.kernels)
        d -= 1.0
        dk = fft.rfftn(d, workers=WORKERS, overwrite_x=True)
        del d
        if measure and self.bands is not None:
            self.power = self.bands(dk)
        twice = np.full(n // 2 + 1, 2.0)
        twice[0] = twice[-1] = 1.0
        energy = float(np.einsum("ijk,ijk,k->", np.abs(dk) ** 2, 1.0 / self.k2, twice)) / n ** 6
        dk /= self.k2
        grid = np.empty((3, n, n, n))
        for i in range(3):
            grid[i] = fft.irfftn(1j * self.k[i] * dk, s=(n,) * 3, workers=WORKERS, overwrite_x=True)
        out = np.zeros_like(x)
        if self.kernels is None:
            for cell, w in _stencil(x, n, self.length):
                out += w * grid.reshape(3, -1)[:, cell]
        else:
            self.kernels.lib.imm_gather(x, grid, out, count, n, n / self.length, self.kernels.threads)
        return out, energy


def growth(a, rate, bg=None):
    """Amplitude and d ln D / d ln a of small waves at the scale factors a, over the
    amplitude at a[0], where they grow at `rate`. The gravity is that of run(): particles
    alone, whatever the expansion. Each has the shape (len(a),) + shape of rate."""
    bg = bg or Background()
    source, h = 1.5 * (bg.Omega_b + bg.Omega_cdm), 1e-4

    def slope(x, y):
        now = math.exp(x)
        bend = 2.0 + math.log(bg.E(now * math.exp(h)) / bg.E(now * math.exp(-h))) / (2.0 * h)
        return np.array([y[1], -bend * y[1] + source / (now ** 3 * bg.E(now) ** 2) * y[0]])
    y, out = np.eye(2), [np.eye(2)]                          # a wave at rest with height 1, and one without height that moves
    for left, right in zip(np.log(a), np.log(a[1:])):
        m = max(1, math.ceil((right - left) / 0.01))
        s = (right - left) / m
        for i in range(m):
            x = left + i * s
            p = slope(x, y)
            q = slope(x + s / 2, y + s / 2 * p)
            r = slope(x + s / 2, y + s / 2 * q)
            y = y + s / 6 * (p + 2 * q + 2 * r + slope(x + s, y + s * r))
        out.append(y)
    out = np.array(out)
    D, moving = (np.multiply.outer(out[:, i, 0], np.ones_like(rate)) + np.multiply.outer(out[:, i, 1], rate) for i in (0, 1))
    return D, moving / D


def nodes(epochs, step=STEP):
    """Scale factors of all steps, and the numbers of those that are epochs."""
    a, at = [epochs[0]], [0]
    for left, right in zip(epochs, epochs[1:]):
        m = max(1, math.ceil(math.log(right / left) / step - 1e-9))
        a += list(np.geomspace(left, right, m + 1)[1:-1]) + [right]
        at.append(len(a) - 1)
    return np.array(a), at


def run(x, u, force, epochs, step=STEP, bg=None, look=None, keep=None, before=()):
    """March from epochs[0] to epochs[-1], scale factors. look(a, x, u, energy) is called
    at each epoch, with velocities u = a v / H0 in Mpc. Returns the final state and the
    cosmic energy at each step: (a, kinetic, potential), both per unit mass in (Mpc H0)^2.
    keep(x, u, log) is called after each step. A stopped run goes on from such a state,
    with its log as `before`."""
    bg = bg or Background()
    source, length = 1.5 * (bg.Omega_b + bg.Omega_cdm), force.length
    a, at = nodes(epochs, step)
    f, e = force(x, measure=True)
    log = list(before)

    def record(i):
        kinetic = 0.5 * float(np.mean(np.einsum("ij,ij->j", u, u))) / a[i] ** 2
        log.append((float(a[i]), kinetic, -0.5 * source * e / a[i]))
        if look and i in at:
            look(float(a[i]), x, u, e)
    if not log:
        record(0)
    for i, (left, right) in enumerate(zip(a, a[1:])):
        if i + 1 < len(log):
            continue
        half = math.sqrt(left * right)
        u += source * _integral(bg, left, half, 2) * f
        x += _integral(bg, left, right, 3) * u
        np.mod(x, length, out=x)
        f, e = force(x, measure=i + 1 in at)
        u += source * _integral(bg, half, right, 2) * f
        record(i + 1)
        if keep:
            keep(x, u, log)
    return x, u, log


def energy_error(log, bg=None):
    """What the Layzer-Irvine equation d(K + W)/da = -(2K + W)/a leaves over at the end,
    as a share of the potential energy."""
    a, K, W = np.array(log).T
    lost = np.concatenate([[0.0], np.cumsum(0.5 * np.diff(np.log(a)) * ((2 * K + W)[1:] + (2 * K + W)[:-1]))])
    return float(((K + W + lost)[-1] - (K + W)[0]) / abs(W[-1]))


# -- measurements ------------------------------------------------------------------------------
def density(x, n, length=LENGTH, kernels=None):
    """Density over the mean on n^3 mesh points."""
    if kernels is None:
        return counts(x, n, length) * (n ** 3 / x.shape[1])
    d = np.zeros((n,) * 3)
    kernels.lib.imm_count(np.ascontiguousarray(x, dtype=float), d, x.shape[1], n, n / length)
    return d * (n ** 3 / x.shape[1])


class Bands:
    """Mean power of the waves of a mesh in bands: single shells of the longest waves, then
    equal steps of ln k. Calling it with the transform of the density contrast gives P
    [Mpc^3], with the smoothing of the mesh divided out. .k is the mean wave number [1/Mpc]
    and .waves the number of waves. Particles thrown at random would add length^3 / count.
    A lattice adds nothing until it has dissolved, so this is left in."""

    def __init__(self, n, length=LENGTH, single=6, per_decade=12):
        top = n // 2
        far = np.arange(3 * top * top + 1)
        # the same edges for every mesh, as far as it reaches
        edge = np.r_[np.arange(1, single + 1) - 0.5, (single + 0.5) * 10.0 ** (np.arange(5 * per_decade) / per_decade)]
        edge = edge[edge <= top]
        self.which = np.digitize(np.sqrt(far), edge)                 # 0 is the mean, the last lies beyond the mesh
        self.n, self.length, self.many = n, length, len(edge) - 1
        i = np.rint(np.fft.fftfreq(n) * n).astype(int)
        self.i, self.square = i, i[:, None] ** 2 + np.arange(top + 1)[None, :] ** 2
        w = np.sinc(i / n) ** -4
        self.w, self.plane = w, w[:, None] * w[None, :top + 1] * np.where(np.arange(top + 1) % top == 0, 1.0, 2.0)
        self.count = np.where(np.arange(top + 1) % top == 0, 1.0, 2.0)[None, :]
        self.waves, k = np.zeros(self.many), np.zeros(self.many)
        for v in i:
            b, r = self.which[v * v + self.square], np.sqrt(v * v + self.square)
            c = np.broadcast_to(self.count, b.shape)
            self.waves += self._sum(b, c)
            k += self._sum(b, c * r)
        self.k = 2.0 * math.pi / length * k / self.waves

    def _sum(self, b, q):
        return np.bincount(b.ravel(), weights=q.ravel(), minlength=self.many + 2)[1:self.many + 1]

    def __call__(self, dk):
        total = np.zeros(self.many)
        for v, w, plane in zip(self.i, self.w, dk):
            total += self._sum(self.which[v * v + self.square], (plane.real ** 2 + plane.imag ** 2) * (w * self.plane))
        return total / self.waves * self.length ** 3 / self.n ** 6


def spread_in_spheres(d, radius, length=LENGTH):
    """Standard deviation of the density in spheres of a comoving radius [Mpc]."""
    n = len(d)
    dk = np.abs(fft.rfftn(d, workers=WORKERS)) ** 2 / n ** 6
    i = numbers(n)
    y = 2.0 * math.pi / length * np.sqrt(i[0] ** 2 + i[1] ** 2 + i[2] ** 2) * radius
    y[0, 0, 0] = 1.0
    w = 3.0 * (np.sin(y) - y * np.cos(y)) / y ** 3
    w[0, 0, 0] = 0.0
    many = np.where((i[2] == 0) | (i[2] == n // 2), 1.0, 2.0)
    return math.sqrt(float(np.sum(many * dk * w * w)))
