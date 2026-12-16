import numpy as np
rho, L = 900.0, 3.34e5          # ClimaSeaIce ice density, latent heat
Qow, k, dT = 300.0, 2.0, 18.0   # open-water heat loss (W/m2), ice conductivity, Tf - Ts (K)
dt = 600.0
def run(rule, h0, a0, h_init, days):
    a, v = a0, a0*h_init
    out = {}
    for n in range(int(days*86400/dt)):
        h = v/a if a > 0 else 0.0
        Fow = (1-a)*Qow/(rho*L)                       # frazil, per cell (m/s)
        Qc = min(Qow, k*dT/h) if h >= 0.05 else Qow   # conduction under ice (thin ice loses like water)
        Fb = a*Qc/(rho*L)                             # growth under the ice, per cell
        dv = Fow + Fb
        if rule == "climaseaice":    da = (1-a)/h0*dv          # total volume tendency closes leads
        else:                        da = Fow/h0               # Hibler: open-water growth only
        a = min(1.0, a + dt*da); v = v + dt*dv
        d = (n+1)*dt/86400
        for t in (1, 3, 10, 30):
            if abs(d-t) < 1e-9: out[t] = (a, v)
    return out
print("Freeze-up from open water: concentration and ice volume (m) after 1, 3, 10, 30 days")
for rule, h0 in [("climaseaice",0.05),("climaseaice",0.3),("climaseaice",1.0),
                 ("hibler",0.05),("hibler",0.3),("hibler",0.5),("hibler",1.0)]:
    o = run(rule, h0, 0.0, 0.0, 30)
    print(f"{rule:12s} h0={h0:4.2f}: " + "  ".join(f"d{t}: A={o[t][0]:.3f} V={o[t][1]:.3f}" for t in (1,3,10,30)))
print("\nCompact pack, A=0.97, h=2 m: time for open water to fall to 1% and volume after 30 days")
for rule, h0 in [("climaseaice",0.05),("climaseaice",0.3),("hibler",0.05),("hibler",0.3),("hibler",0.5)]:
    a, v, t = 0.97, 0.97*2.0, None
    for n in range(int(30*86400/dt)):
        h = v/a; Fow=(1-a)*Qow/(rho*L); Fb=a*min(Qow,k*dT/h)/(rho*L); dv=Fow+Fb
        da = (1-a)/h0*dv if rule=="climaseaice" else Fow/h0
        a=min(1.0,a+dt*da); v+=dt*dv
        if t is None and a >= 0.99: t=(n+1)*dt/86400
    print(f"{rule:12s} h0={h0:4.2f}: 1% open water after {t if t else '>30':} days, V(30 d)={v:.3f} m")
