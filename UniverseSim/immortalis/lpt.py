"""Band-limited second-order initial conditions for growing modes.

At the starting epoch the input delta already contains linear growth.
The baseline uses the Einstein-de Sitter coefficient 3/7 and the product
rule for supplied linear growth. A separate flat matter + Lambda option
uses a time-dependent scalar coefficient and its derivative. Neither
implements second-order Boltzmann evolution or multi-species kernels.
"""
import numpy as np
from .field import displacement, peculiar_velocity, wavevectors, wavenumbers


def quadratic(delta, growth, length, *, growth_model=None):
    """Return second-order displacement and d(displacement)/d ln a, in Mpc.

    The initial Fourier support is strictly inside half the Nyquist sphere
    so products do not alias. Only transform a small base grid and prolong
    to fine grids after computing both orders.
    """
    if growth_model is not None:
        from .lpt_growth import Growth
        if (not isinstance(growth_model,Growth) or not np.isfinite(growth_model.coefficient)
            or not np.isfinite(growth_model.coefficient_derivative) or growth_model.coefficient<=0):
            raise ValueError("Invalid growth coefficient")
    n = len(delta)
    k = wavevectors(n,length)
    norm = wavenumbers(n,length)
    modes = np.fft.fftn(delta)
    if (delta.shape != norm.shape or not np.isrealobj(delta) or
            not np.isfinite(delta).all() or not np.isrealobj(growth)):
        raise ValueError("Real cubic density field and real growth required")
    f = np.broadcast_to(growth,norm.shape)
    inv = (-np.arange(n)) % n
    if not np.isfinite(f).all() or not np.array_equal(f,f[np.ix_(inv,inv,inv)]):
        raise ValueError("Growth must be finite and even")
    keep = (norm>0) & (norm < .5*np.pi*n/length)
    if np.max(np.abs(modes[~keep])) > 1e-12*np.max(np.abs(modes)):
        raise ValueError("2LPT requires mean zero and k strictly below half Nyquist")
    factor = np.zeros_like(modes)
    factor[keep] = modes[keep]/norm[keep]**2

    def hessian(i,j):
        h = k[i]*k[j]*factor
        return np.fft.ifftn(h).real, np.fft.ifftn(f*h).real

    trace = [hessian(i,i) for i in range(3)]
    s, ds = np.zeros_like(norm), np.zeros_like(norm)
    for i,j in ((0,1),(0,2),(1,2)):
        a, da = trace[i]
        b, db = trace[j]
        c, dc = hessian(i,j)
        s += a*b-c*c
        ds += da*b+a*db-2*c*dc

    def solve(source):
        # Remove only roundoff at zero and at nonphysical Nyquist modes.
        z = np.fft.fftn(source)
        z[n//2,:,:] = z[:,n//2,:] = z[:,:,n//2] = 0
        z[0,0,0] = 0
        return displacement(np.fft.ifftn(z).real,length)

    # In this convention the source already contains both factors of
    # D1. A changing R=D2/D1^2 adds R' times the undifferentiated source.
    shape,rate=solve(s),solve(ds)
    if growth_model is None:
        return (3./7)*shape,(3./7)*rate
    c=growth_model.coefficient
    return c*shape,c*rate+growth_model.coefficient_derivative*shape


def lpt_fields(delta, growth, length, bg, a, order=2, *, kernel="eds"):
    """Return comoving displacements (Mpc) and physical peculiar km/s."""
    if order not in (1,2):
        raise ValueError("Order must be 1 or 2")
    if kernel not in ("eds","flat_lambda"):
        raise ValueError("Unknown growth kernel")
    model=None
    if kernel=="flat_lambda":
        from .lpt_growth import from_background
        model=from_background(bg,a)
        if not np.allclose(growth,model.log_rate,rtol=1.e-9,atol=1.e-12):
            raise ValueError("Use the scale-independent growing mode for flat_lambda")
    psi = displacement(delta,length)
    v = peculiar_velocity(delta,growth,length,a,bg.H(a))
    if order==2:
        second, derivative = quadratic(delta,growth,length,growth_model=model)
        psi += second
        v += a*bg.H_km_s_Mpc(a)*derivative
    return psi,v
