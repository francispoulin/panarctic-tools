"""Steady coupled slab-ice + Ekman-ocean problem (f-plane, uniform wind).
Complex notation U = u + i v. Wind along +x."""
import numpy as np
rho_a, rho_w, rho_i, kappa = 1.3, 1025., 917., 0.4

def ocean_operator(dz, K, f):
    """Finite-volume steady operator: i f U_k dz_k = F_{k+1/2}-F_{k-1/2}, F = K dU/dz.
    Index 0 = top cell. Returns matrix A with A U = b, b[0] = tau/rho_w."""
    n = len(dz); A = np.zeros((n, n), complex)
    zc = -np.cumsum(dz) + dz/2
    for k in range(n):
        A[k, k] += 1j*f*dz[k]
        if k > 0:                       # flux through upper face of cell k
            g = K/(zc[k-1]-zc[k]); A[k, k] += g; A[k, k-1] -= g
        if k < n-1:                     # flux through lower face
            g = K/(zc[k]-zc[k+1]); A[k, k] += g; A[k, k+1] -= g
    return A, zc

def solve(U10=10., Ca=1.63e-3, Cw=5e-3, K=0.01, h=1.5, f=1.4e-4, dz_top=None, H=300., ref="top"):
    """ref='top': drag against top-cell velocity (as in our model).
    dz_top=None -> continuous analytic Ekman; otherwise uniform grid of that spacing."""
    m = rho_i*h
    tau_a = rho_a*Ca*U10**2
    if dz_top is None:
        lam = (1+1j)*np.sqrt(f/(2*K))
        surf = lambda tau: tau/(rho_w*K*lam)      # U(0)
        prof = None
    else:
        dz = np.full(int(round(H/dz_top)), dz_top)
        A, zc = ocean_operator(dz, K, f)
        e0 = np.zeros(len(dz), complex); e0[0] = 1.0
        G = np.linalg.solve(A, e0)                # response to unit kinematic stress
        surf = lambda tau: tau/rho_w*G[0]
        prof = (zc, G)
    # unknowns: ice velocity Ui and ice-ocean stress tau (complex); solve with fsolve
    from scipy.optimize import fsolve
    def res(x):
        Ui = x[0]+1j*x[1]; tau = x[2]+1j*x[3]
        du = Ui - surf(tau)
        r1 = (1j*f*m*Ui - (tau_a - tau))/tau_a
        r2 = (tau - rho_w*Cw*abs(du)*du)/tau_a
        return [r1.real, r1.imag, r2.real, r2.imag]
    x, info, ier, msg = fsolve(res, [0.02*U10, -0.01*U10, tau_a, 0.0], full_output=True, xtol=1e-12)
    assert ier == 1, msg
    Ui = x[0]+1j*x[1]; tau = x[2]+1j*x[3]; U0 = surf(tau)
    return dict(Ui=Ui, U0=U0, slip=Ui-U0, tau=tau, tau_a=tau_a,
                prof=None if prof is None else (prof[0], prof[1]*tau/rho_w))

def deg(z): return -np.degrees(np.angle(z))   # clockwise (to the right) positive

if __name__ == "__main__":
    print("Free drift over still water: |u|/U10 = sqrt(rho_a Ca/(rho_w Cw))")
    for Ca in (1.63e-3, 1.4e-3, 0.8e-3):
        print(f"  Ca={Ca:.2e}, Cw=5e-3: {100*np.sqrt(rho_a*Ca/(rho_w*5e-3)):.2f} %")
    print("\nContinuous Ekman ocean, K varies (U10=10, h=1.5):")
    print("Ca       Cw      K      ice%  turn  |U0|   |slip|")
    for Ca in (1.63e-3, 0.8e-3):
        for Cw in (5e-3, 1e-2):
            for K in (0.003, 0.01, 0.03):
                r = solve(Ca=Ca, Cw=Cw, K=K)
                print(f"{Ca:.2e} {Cw:.0e} {K:6.3f} {10*abs(r['Ui']):5.2f} {deg(r['Ui']):5.0f} {abs(r['U0']):.3f}  {abs(r['slip']):.3f}")
    print("\nGrid effect, K=0.01 (delta = 12 m), Ca=1.63e-3, Cw=5e-3, drag vs top cell:")
    for dz in (None, 0.25, 1., 2., 4., 8.):
        r = solve(dz_top=dz)
        print(f"  dz={str(dz):5s} ice {10*abs(r['Ui']):.2f}% turn {deg(r['Ui']):4.0f}  top cell {abs(r['U0']):.3f}  slip {abs(r['slip']):.3f}")
    print("\nTransport check (should equal tau_a/(rho_w f) = %.1f m2/s):" % (rho_a*1.63e-3*100/(rho_w*1.4e-4)))
    r = solve(dz_top=1.0); zc, U = r['prof']
    M = rho_i*1.5*r['Ui']/rho_w + np.sum(U*1.0)
    print("  |M| = %.2f, angle %.1f deg right" % (abs(M), deg(M)))
    print("\nLog-law Cw = (kappa/ln(z1/z0))^2:")
    for z1 in (0.25, 0.5, 2., 4.):
        print("  z1=%5.2f: " % z1 + "  ".join(f"z0={z0:g}: {(kappa/np.log(z1/z0))**2:.2e}" for z0 in (1e-4, 1e-3, 1e-2, 5e-2)))
    print("\nAir side, 10 m: " + "  ".join(f"z0={z0:g}: {(kappa/np.log(10/z0))**2:.2e}" for z0 in (1e-4, 5e-4, 1e-3)))
