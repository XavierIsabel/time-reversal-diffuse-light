"""Within-region DRIFT plus thermal motion: does |U| ignore the flow and g1 inflate D_B?

DCS separates motion by the SHAPE of the mean-squared displacement: MSD ~ tau for Brownian,
MSD ~ tau^2 for directed/ballistic flow. We model the flow-like component as a slow OU process
(tau_flow = 20 tau_c), whose MSD is ballistic over the lags that matter, INDEPENDENT per region
and time-REVERSIBLE. The thermal component carries the directed A->B coupling as before.

  (a) alpha = 0 with flow present  ->  |U| must stay ~0. Flow is reversible; this is a
      broken-detailed-balance measurement, not a flow meter.
  (b) alpha = 0.8 with flow present ->  |U| must still equal its closed form,
      |U| = D(tau*)/sqrt(det S),  D = alpha sig_th^2 (1 - e^{-2 tau_0/tau_c}),
      det S = (sig_th^2 + sig_f^2)^2 - (alpha sig_th^2 e^{-tau_0/tau_c})^2
  and g1 must degrade steadily with the flow amplitude in BOTH arms -- that is the D_B inflation.
"""
import json, numpy as np, verify_estimator as V
N,NP,ND = 100_000, 100, 8
TAU_F = 20 * V.TAU_C
def ou(rng,n,sig,tc):
    rho=np.exp(-V.DT/tc); w=rng.normal(size=n)*sig*np.sqrt(1-rho**2); w[0]=rng.normal()*sig
    x=np.empty(n); a=0.0
    for t in range(n): a=rho*a+w[t]; x[t]=a
    return x
def medium(rng,n,alpha,sig_th,sig_f):
    lag=V.LAG
    a=ou(rng,n+lag,sig_th,V.TAU_C); xi=ou(rng,n,sig_th,V.TAU_C)
    x_a=a[lag:]+ou(rng,n,sig_f,TAU_F) if sig_f>0 else a[lag:]
    x_b=alpha*a[:-lag]+np.sqrt(1-alpha**2)*xi
    if sig_f>0: x_b=x_b+ou(rng,n,sig_f,TAU_F)
    return x_a,x_b
def g1(x,lag):
    d=x[lag:]-x[:-lag]; return float(np.exp(-(1/3)*V.K0**2*float(np.mean(d**2))*12.0))
S=V.SIGMA_R; K1=np.exp(-V.TAU_0/V.TAU_C); K2=np.exp(-2*V.TAU_0/V.TAU_C)
def pred(alpha,f):
    detS=(S**2+(f*S)**2)**2-(alpha*S**2*K1)**2
    return alpha*S**2*(1-K2)/np.sqrt(detS) if detS>0 else np.nan
rng=np.random.default_rng(9); di,dj=V.photon_sets(rng,leak=0.20); lag=V.LAG
print(f"{'flow/therm':>11} {'alpha':>6} {'g1':>9} {'D_B infl':>9} {'|U| pred':>10} {'|U| meas':>10} {'+-':>8}")
rows=[]
for f in (0.0,1.0,2.0,4.0):
    for alpha in (0.0,0.8):
        r2=np.random.default_rng(31); xa,xb=medium(r2,N,alpha,S,f*S)
        g=g1(xa,lag); infl=(-np.log(g))/(-np.log(g1(ou(np.random.default_rng(31),N,S,V.TAU_C),lag)))
        us=[]
        for d in range(ND):
            pr=np.random.default_rng(600000+d)
            Ii=V.intensity(di,pr.uniform(0,2*np.pi,V.N_PH),xa,xb)
            Ij=V.intensity(dj,pr.uniform(0,2*np.pi,V.N_PH),xa,xb)
            num=V.xcorr(Ii,Ij,lag)-V.xcorr(Ij,Ii,lag)
            gr=V.xcorr(Ii,Ii,0)*V.xcorr(Ij,Ij,0)-V.xcorr(Ii,Ij,0)**2
            if gr>0: us.append(abs(num)/np.sqrt(gr))
        us=np.array(us); p=pred(alpha,f)
        rows.append(dict(flow=f,alpha=alpha,g1=g,infl=infl,pred=float(p),meas=float(us.mean()),
                         se=float(us.std(ddof=1)/np.sqrt(len(us)))))
        print(f"{f:>11.1f} {alpha:>6.1f} {g:>9.5f} {infl:>9.2f} {p:>10.5f} {us.mean():>10.5f} "
              f"{us.std(ddof=1)/np.sqrt(len(us)):>8.5f}",flush=True)
json.dump(rows,open("drift_test.json","w"),indent=1)
