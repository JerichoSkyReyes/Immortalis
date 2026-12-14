"""Periodic Gaussian realization of the linear total-matter density contrast,
with its first-order Lagrangian (Zel'dovich) displacement and linear
peculiar velocity.

Distances in comoving Mpc, k in inverse Mpc, P in Mpc cubed, velocities in
km/s (peculiar, i.e. physical). Optional dependencies only. No particle
masses, no second-order (2LPT) terms and no nonlinear dynamics.

Sign conventions, used throughout and tested:
    delta = -div(psi)          so psi_k = i k delta_k / k^2
    v     = a H f psi          linear growing mode, f = dlnD/dlna
Matter therefore moves toward overdensities: for delta = A cos(kx),
psi_x = -(A/k) sin(kx).
"""
import math
import numpy as np
from .parameters import get_parameters
from .constants import value as _const

_MPC_KM = _const("Mpc") / 1000.0


def wavenumbers(n, length):
    if type(n) is not int or n < 4 or n % 2 or not math.isfinite(length) or length <= 0:
        raise ValueError("Need even grid size >=4 and positive finite side")
    q = 2 * np.pi * np.fft.fftfreq(n, d=length/n)
    return np.sqrt(q[:, None, None]**2 + q[None, :, None]**2 + q[None, None, :]**2)


def wavevectors(n, length):
    """Component grids (kx, ky, kz), each broadcastable to (n, n, n).

    Nyquist components are zeroed: on an even grid the Nyquist mode is its
    own conjugate, so i*k at that index cannot give a real derivative.
    """
    wavenumbers(n, length)  # validation only
    q = 2 * np.pi * np.fft.fftfreq(n, d=length/n)
    q[n // 2] = 0.0
    return q[:, None, None], q[None, :, None], q[None, None, :]


def draw(power, length, seed):
    """FFT of unit white noise has E|W_k|²=N³. Target E|δ_k|²=N⁶ P(k)/L³."""
    n = power.shape[0]
    if power.shape != (n,n,n) or not math.isfinite(length) or length <= 0:
        raise ValueError("Expected cubic power grid and finite positive side")
    if not np.isfinite(power).all() or np.any(power < 0) or power[0,0,0] != 0:
        raise ValueError("Power must be nonnegative, finite and zero at DC")
    inv = (-np.arange(n)) % n
    if not np.array_equal(power, power[np.ix_(inv,inv,inv)]):
        raise ValueError("Conjugate modes must have equal power")
    noise = np.random.Generator(np.random.PCG64(seed)).standard_normal(power.shape)
    return np.fft.ifftn(np.fft.fftn(noise) * np.sqrt(power * (n/length)**3)).real


def shells(delta, k, power, length, count=16):
    """Full grid counts include both partners of each conjugate pair."""
    measured = abs(np.fft.fftn(delta))**2 * length**3 / delta.size**2
    mask = power > 0
    edges = np.geomspace(k[mask].min(), k[mask].max(), count + 1)
    out = []
    for i, (lo, hi) in enumerate(zip(edges, edges[1:])):
        use = mask & (k >= lo) & ((k <= hi) if i == count-1 else (k < hi))
        if use.any():
            out.append(dict(modes=int(use.sum()), k=float(k[use].mean()),
                            target=float(power[use].mean()), sample=float(measured[use].mean())))
    return out


def _check_delta(delta, length):
    n = delta.shape[0] if delta.ndim == 3 else 0
    if delta.shape != (n, n, n) or not np.isrealobj(delta) or not np.isfinite(delta).all():
        raise ValueError("Expected a finite cubic density grid")
    if not math.isfinite(length) or length <= 0:
        raise ValueError("Side must be positive and finite")
    return n


def _displacement_k(delta, length):
    n = _check_delta(delta, length)
    kx, ky, kz = wavevectors(n, length)
    k2 = kx**2 + ky**2 + kz**2
    dk = np.fft.fftn(delta)
    if abs(dk[0,0,0]) > 1e-12 * abs(dk).max():
        raise ValueError("A periodic displacement requires zero mean contrast")
    nyq = np.zeros((n, n, n), bool)
    for axis in range(3):
        idx = [slice(None)] * 3
        idx[axis] = n // 2
        nyq[tuple(idx)] = True
    if np.any(abs(dk[nyq]) > 1e-12 * abs(dk).max()):
        raise ValueError("Density has power on a Nyquist plane; "
                         "its gradient is undefined on this grid")
    with np.errstate(divide="ignore", invalid="ignore"):
        g = np.where(k2 > 0, 1j * dk / k2, 0)
    return n, [g * kx, g * ky, g * kz]


def displacement(delta, length):
    """First-order Lagrangian displacement psi, shape (3, n, n, n), comoving Mpc.

    Solves delta = -div(psi) with curl(psi) = 0 spectrally. Zel'dovich
    positions are x = q + psi for psi computed from delta at the same epoch.
    """
    _, comps = _displacement_k(delta, length)
    return np.stack([np.fft.ifftn(c).real for c in comps])


def peculiar_velocity(delta, growth_rate, length, a, hubble):
    """Linear peculiar velocity v = a H f psi, shape (3, n, n, n), km/s.

    growth_rate is f(k) on the FFT grid (or a scalar) for the same epoch as
    delta; hubble is H(a) in s^-1 and a the scale factor. Valid where linear
    theory and the Newtonian limit k >> aH both hold.
    """
    if not (0 < a <= 1 and math.isfinite(hubble) and hubble > 0):
        raise ValueError("Need 0 < a <= 1 and positive finite H in s^-1")
    n, comps = _displacement_k(delta, length)
    if not np.isrealobj(growth_rate):
        raise ValueError("Real growth rate required")
    f = np.broadcast_to(np.asarray(growth_rate, float), (n, n, n))
    if not np.isfinite(f).all():
        raise ValueError("Growth rate must be finite")
    neg = (-np.arange(n)) % n
    if not np.array_equal(f, f[np.ix_(neg, neg, neg)]):
        raise ValueError("Growth must match at opposite wavevectors")
    scale = a * hubble * _MPC_KM * f
    return np.stack([np.fft.ifftn(c * scale).real for c in comps])


def _camb_matter(k, length, redshifts, component="delta_tot"):
    """CAMB matter interpolator for the fixed v8 default fit, plus the grid
    modes kept (0 < k < pi N / L) and their unique-k inverse index."""
    if component not in ("delta_tot", "delta_nonu"):
        raise ValueError("Expected total matter or CDM + baryons")
    import camb
    p = get_parameters()
    pars = camb.CAMBparams()
    pars.set_cosmology(H0=p.H0, ombh2=p.omega_b, omch2=p.omega_cdm, omk=p.Omega_k,
                       mnu=p.sum_m_nu_eV, nnu=p.N_eff, TCMB=p.T_cmb_K,
                       tau=p.tau_reio, num_massive_neutrinos=p.n_massive,
                       neutrino_hierarchy="degenerate")
    pars.InitPower.set_params(As=math.exp(p.ln10As)/1e10, ns=p.n_s, pivot_scalar=0.05)
    cutoff = np.pi * len(k) / length
    pars.WantCls = False
    pars.set_matter_power(redshifts=redshifts, kmax=max(1.0, 1.2*cutoff), nonlinear=False)
    pk = camb.get_results(pars).get_matter_power_interpolator(
        nonlinear=False, hubble_units=False, k_hunit=False, var1=component, var2=component)
    use = (k > 0) & (k < cutoff)
    q, indexes = np.unique(k[use], return_inverse=True)
    if q[0] < pk.kmin or q[-1] > pk.kmax:
        raise ValueError("Grid outside CAMB interpolation range")
    for z in redshifts:
        if not pk.zmin <= z <= pk.zmax:
            raise ValueError("Redshift outside CAMB interpolation range")
    return pk, use, q, indexes


def linear_power(k, length, redshifts):
    """Fixed v8 default fit only. Exclude the Nyquist sphere boundary and corners."""
    redshifts = tuple(redshifts)
    pk, use, q, indexes = _camb_matter(k, length, redshifts)
    for z in redshifts:
        power = np.zeros_like(k)
        power[use] = pk.P(z, q)[indexes]
        yield z, power


GROWTH_DLNA = 0.01


def linear_growth(k, length, redshifts, dlna=GROWTH_DLNA, *, component="delta_tot"):
    """Yield (z, power, f) with f(k) = dlnD/dlna = 0.5 dlnP/dlna from CAMB.

    f is a central difference in ln a of the selected CAMB density spectrum, with
    the neighbouring redshifts added as CAMB output nodes so no redshift
    interpolation enters. It is scale dependent (massive neutrinos, baryon
    lag, and synchronous-gauge horizon terms at the largest scales). The
    default power agrees with linear_power within CAMB time-step error. f is zero where power is.
    """
    if not 0 < dlna <= 0.05:
        raise ValueError("dlna must be in (0, 0.05]")
    redshifts = tuple(redshifts)
    if not redshifts or any(not math.isfinite(z) or z < math.expm1(dlna) for z in redshifts):
        raise ValueError("Central differences require valid, nonfuture redshift nodes")
    nodes = []
    for z in redshifts:
        nodes += [(1+z)*math.exp(dlna) - 1, z, (1+z)*math.exp(-dlna) - 1]
    pk, use, q, indexes = _camb_matter(k, length, sorted(set(nodes), reverse=True), component)
    for z in redshifts:
        earlier = pk.P((1+z)*math.exp(dlna) - 1, q)
        later = pk.P((1+z)*math.exp(-dlna) - 1, q)
        power = np.zeros_like(k)
        power[use] = pk.P(z, q)[indexes]
        f = np.zeros_like(k)
        f[use] = (0.25 / dlna * np.log(later / earlier))[indexes]
        yield z, power, f
