# vv6_boot_cov.py -- B4 step 3.2 coverage, V6 single-evaluation form: for each delta-interval [dlo, dhi] choose
# G0 = 0.97 * L3 * (1 - e^{-dlo}) and check Gamma_up(G0) < G0 (=> G <= G0 by the shift argument => Y1 = G/(1-e^{-delta})
# <= G0/(1-e^{-dlo}) < L3 = 441,521,100,365).  Also reports Gamma_up(G0) itself.
import sys, time, math
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import vv6_boot as B
L3 = 441521100365
ivs = [(float(a), float(b)) for a, b in (x.split(',') for x in sys.argv[1:])]
for dlo, dhi in ivs:
    t = time.time()
    eps = min(dhi, B.LL2)
    G0 = 0.97 * L3 * (-math.expm1(-dlo))
    g, C = B.gamma_up(G0, dlo, eps, ('R', 'L'), st=0.05, H0=55.0)
    print('delta in [%.3g, %.3g]: G0 = %.5g, Gamma_up(G0) = %.5g  -> %s ; Y1 <= %.4g (vs L3 4.415e11)  (%.0fs)'
          % (dlo, dhi, G0, g, 'G <= G0 PROVED' if g < G0 else 'FAILS', G0 / (-math.expm1(-dlo)), time.time() - t), flush=True)
