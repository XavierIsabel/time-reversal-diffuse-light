"""DRIVEN motion INSIDE one region: which route sees it?

A scalar stationary GAUSSIAN process is reversible exactly, so a driven cycle observed through one
Gaussian coordinate is invisible. To make a single region genuinely irreversible it must be
non-Gaussian: here a 3-state cycle with asymmetric rates, x_A hopping 0 -> 1 -> 2 -> 0 more often
than the reverse. Stationary, non-Gaussian, manifestly irreversible. Region B is an independent
thermal OU. THERE IS NO COUPLING BETWEEN THE REGIONS.

  two-detector |U| : should be ~0. D(tau) = C_AB - C_BA needs CROSS-region asymmetry, and the
                     regions are independent. This is the design spec's own scope statement --
                     "spatial structure is required, not incidental" -- made executable.
  one-detector EPR : should be > 0. An instantaneous map of an irreversible process is generically
                     irreversible, and the single-detector route reads exactly that.
"""
import json, numpy as np, verify_estimator as V
from single_detector import ordinal_epr, one_detector
N,NP,ND=100_000,80,8
def cycle(rng,n,sig,p_fwd,dwell):
    """3-state directed cycle; p_fwd=0.5 is the reversible control."""
    lv=np.array([-1.0,0.0,1.0])*sig; s=0; out=np.empty(n)
    hop=rng.random(n)<(1.0/dwell); dirn=rng.random(n)<p_fwd
    for t in range(n):
        if hop[t]: s=(s+1)%3 if dirn[t] else (s-1)%3
        out[t]=lv[s]
    return out
def ou(rng,n,sig,tc):
    rho=np.exp(-V.DT/tc); w=rng.normal(size=n)*sig*np.sqrt(1-rho**2); w[0]=rng.normal()*sig
    x=np.empty(n); a=0.0
    for t in range(n): a=rho*a+w[t]; x[t]=a
    return x
SIG=2e-5   # phi_rms ~ 0.63 rad: inside the single-detector window
rng=np.random.default_rng(3); det_bal=one_detector(rng,leak=1.0)
di,dj=V.photon_sets(np.random.default_rng(3),leak=0.20); lag=V.LAG
print(f"phi_rms ~ {np.sqrt(12)*V.K0*np.sqrt(2/3)*SIG:.3f} rad\n")
print(f"{'p_fwd':>7} {'drive':>8} | {'|U| 2-det':>10} {'+-':>8} | {'EPR 1-det':>10} {'+-':>8} {'z':>6}")
rows=[]
for p in (0.5,0.7,0.9,1.0):
    r2=np.random.default_rng(41)
    xa=cycle(r2,N,SIG,p,dwell=8.0); xb=ou(r2,N,SIG,V.TAU_C)
    us=[];ep=[]
    for d in range(ND):
        pr=np.random.default_rng(700000+d)
        Ii=V.intensity(di,pr.uniform(0,2*np.pi,V.N_PH),xa,xb)
        Ij=V.intensity(dj,pr.uniform(0,2*np.pi,V.N_PH),xa,xb)
        num=V.xcorr(Ii,Ij,lag)-V.xcorr(Ij,Ii,lag)
        g=V.xcorr(Ii,Ii,0)*V.xcorr(Ij,Ij,0)-V.xcorr(Ii,Ij,0)**2
        if g>0: us.append(abs(num)/np.sqrt(g))
        Ib=V.intensity(det_bal,pr.uniform(0,2*np.pi,NP),xa,xb)
        ep.append(ordinal_epr(np.asarray(Ib,float)))
    us=np.array(us);ep=np.array(ep)
    rows.append(dict(p=p,u=float(us.mean()),use=float(us.std(ddof=1)/np.sqrt(len(us))),
                     epr=float(ep.mean()),epse=float(ep.std(ddof=1)/np.sqrt(len(ep)))))
    print(f"{p:>7.2f} {2*p-1:>8.2f} | {us.mean():>10.5f} {us.std(ddof=1)/np.sqrt(len(us)):>8.5f} | "
          f"{ep.mean():>10.5f} {ep.std(ddof=1)/np.sqrt(len(ep)):>8.5f}",flush=True)
base=rows[0]['epr']
print(f"\nEPR relative to the reversible control (p_fwd=0.5, EPR={base:.5f}):")
for r in rows: print(f"  p_fwd={r['p']:.2f}: {r['epr']-base:+.5f}  ({(r['epr']-base)/r['epse']:+.1f} se)")
json.dump(rows,open("driven_region.json","w"),indent=1)
