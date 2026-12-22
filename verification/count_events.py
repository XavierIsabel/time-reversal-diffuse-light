"""How many scattering events does a DETECTED photon actually undergo?

The sweep reports per-region Y (media 2,3) only. `momentum_transfer` is per-medium, so the HOST
(medium 1) column is already recorded and was never read. Total events = sum_media Y / (1 - g).
"""
import sys, numpy as np, jax.numpy as jnp, jax.random as jr
import os
_JT = os.environ.get("JTISSUE", "jtissue")   # path to a jtissue checkout, branch feat/irreversibility
sys.path.insert(0, _JT)
sys.path.insert(0, os.path.join(_JT, "examples"))
import jtissue as jt
jt.enable_x64()
from jtissue import simulate, sources
from jtissue.modalities import correlation
from irreversibility_sweep import scene, mc_budget, DET_CENTRES, DET_RADIUS

G = 0.9
PHOTONS = int(sys.argv[2]) if len(sys.argv) > 2 else 1500
mu_s = float(sys.argv[1])
steps = mc_budget(mu_s)
src = sources.pencil(PHOTONS, [0.0, 0.0, -2.49], [0.0, 0.0, 1.0], medium_id=1)
fin, dep = simulate(src, scene(mu_s), jr.PRNGKey(5), steps, record=["momentum", "opl"])
Y = np.asarray(fin.momentum_transfer)          # (photons, media)
opl = np.asarray(fin.optical_path)
wi = np.asarray(correlation.detector_weights(dep, "reflectance", DET_CENTRES[0], DET_RADIUS))
wj = np.asarray(correlation.detector_weights(dep, "reflectance", DET_CENTRES[1], DET_RADIUS))

print(f"mu_s(host)={mu_s}  region mu_s={10*mu_s}  MC steps={steps}  photons={PHOTONS}")
print(f"Y columns (media 0..3): world, host, regA, regB")
for name, w in (("det_i", wi), ("det_j", wj)):
    m = w > 0
    n = int(m.sum())
    if n == 0:
        print(f"  {name}: EMPTY MASK"); continue
    ww = w[m]
    Ym = Y[m]
    wmean = lambda col: float(np.sum(ww * col) / np.sum(ww))
    y_host, y_a, y_b = wmean(Ym[:, 1]), wmean(Ym[:, 2]), wmean(Ym[:, 3])
    y_tot = y_host + y_a + y_b
    print(f"  {name}: n_in_mask={n:5d}  sum_w={float(ww.sum()):9.2f}")
    print(f"     Y_host={y_host:9.3f}   Y_A={y_a:8.3f}   Y_B={y_b:8.3f}   Y_TOTAL={y_tot:9.3f}")
    print(f"     => scattering events N = Y_total/(1-g) = {y_tot/(1-G):9.0f}")
    print(f"     => in-region events    = {(y_a+y_b)/(1-G):9.0f}    (what the writeup quotes)")
    print(f"     mean OPL (weighted)    = {float(np.sum(ww*opl[m])/np.sum(ww)):8.2f} mm")
