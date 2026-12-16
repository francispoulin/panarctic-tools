"""Ice over a mixing-length ocean boundary layer: drag is computed from roughness z0.
K(z) = kappa u* d / (1 + kappa u* d / Kmax)-type blend: K -> kappa u* d near the ice (log layer),
K -> Kmax = xi kappa u*^2/|f| far from it (McPhee-style neutral planetary scale, xi ~ 0.05).
Wall function: stress between ice and first cell centre uses Cw(z1) = (kappa/ln(z1/z0))^2."""
import numpy as np
from scipy.optimize import fsolve
rho_a, rho_w, rho_i, kappa = 1.3, 1025., 917., 0.4

def column_G(dz, ustar, f, z0, xi=0.05, H=300.):
    """Steady response of the column to a unit kinematic stress at the top (banded solve).
    K = kappa u* (d + z0) up to the planetary scale, then K = Kmax = kappa u* lambda, lambda = xi u*/|f|."""
    from scipy.linalg import solve_banded
    n = int(round(H/dz)); d = np.arange(n)*dz + dz/2
    faces = np.arange(1, n)*dz
    Kmax = kappa*ustar*xi*ustar/abs(f)
    Kf = np.minimum(kappa*ustar*(faces+z0), Kmax)
    g = Kf/dz
    diag = np.full(n, 1j*f*dz, complex); diag[1:] += g; diag[:-1] += g
    ab = np.zeros((3, n), complex)
    ab[0, 1:] = -g; ab[1] = diag; ab[2, :-1] = -g
    e0 = np.zeros(n, complex); e0[0] = 1.0
    return solve_banded((1, 1), ab, e0), d

def solve(U10=10., Ca=1.63e-3, h=1.5, f=1.4e-4, z0=1e-2, dz=None, xi=0.05, Cw_fixed=None):
    if dz is None: dz = max(0.1, 20*z0)     # first point at >= 10 z0 from the ice
    m = rho_i*h; tau_a = rho_a*Ca*U10**2
    z1 = dz/2
    Cw = (kappa/np.log(z1/z0))**2 if Cw_fixed is None else Cw_fixed
    ustar = np.sqrt(tau_a/rho_w)
    for outer in range(50):                       # K depends on u*: iterate
        G, d = column_G(dz, ustar, f, z0, xi)
        def res(x):
            Ui = x[0]+1j*x[1]; tau = x[2]+1j*x[3]
            du = Ui - tau/rho_w*G[0]
            r1 = (1j*f*m*Ui - (tau_a - tau))/tau_a
            r2 = (tau - rho_w*Cw*abs(du)*du)/tau_a
            return [r1.real, r1.imag, r2.real, r2.imag]
        x = fsolve(res, [0.2, -0.1, tau_a, 0.], xtol=1e-12)
        Ui = x[0]+1j*x[1]; tau = x[2]+1j*x[3]
        new = np.sqrt(abs(tau)/rho_w)
        if abs(new-ustar) < 1e-9: break
        ustar = 0.5*(ustar+new)
    U = tau/rho_w*G
    return dict(Ui=Ui, tau=tau, U=U, d=d, ustar=ustar, Cw=Cw,
                Cw_bulk=abs(tau)/(rho_w*abs(Ui)**2),                 # vs still deep water
                beta=np.degrees(np.angle(Ui) - np.angle(tau)))       # stress turned left of (Ui - deep)

def deg(z): return -np.degrees(np.angle(z))

if __name__ == "__main__":
    print("Resolved OBL (dz=max(0.1, 20 z0)), only z0 given. U10=10, Ca=1.63e-3:")
    print(" z0      ice%  turn   u*     bulk Cw   stress angle  top-cell(0.1m) speed")
    for z0 in (1e-4, 1e-3, 1e-2, 3e-2, 6e-2, 1e-1):
        r = solve(z0=z0)
        print(f" {z0:6.0e} {10*abs(r['Ui']):5.2f} {deg(r['Ui']):5.0f}  {r['ustar']:.4f}  {r['Cw_bulk']:.2e}   {r['beta']:5.1f}       {abs(r['U'][0]):.3f}")
    print("\nHalf the air stress (Ca=0.8e-3), z0=1e-2:")
    a = solve(z0=1e-2); b = solve(z0=1e-2, Ca=0.8e-3)
    print(f"  ice speed ratio {abs(b['Ui'])/abs(a['Ui']):.2f}")
    print("\nTruth = resolved OBL z0=1 cm. Same OBL K(z), coarse grid, fixed Cw=5e-3 vs log-law Cw:")
    t = solve(z0=1e-2)
    for dz in (1., 4., 8.):
        r1 = solve(z0=1e-2, dz=dz, Cw_fixed=5e-3)
        r2 = solve(z0=1e-2, dz=dz)
        print(f"  dz={dz}: Cw=5e-3 -> ice {abs(r1['Ui'])/abs(t['Ui']):.2f} x truth, turn {deg(r1['Ui']):.0f};"
              f"  log-law Cw={r2['Cw']:.1e} -> {abs(r2['Ui'])/abs(t['Ui']):.2f} x, turn {deg(r2['Ui']):.0f}  (truth turn {deg(t['Ui']):.0f})")
