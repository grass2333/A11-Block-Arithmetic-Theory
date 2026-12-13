"""vv11_rot.py -- V11 independent tests of C6 sec. 1: FACT H, ROT-1, ROT-2, ROT-3, Theorem ROT (stretch proof).
All lambda arithmetic in exact scaled integers (vv11_lib)."""
import sys, os, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from math import gcd, log2, ceil
from vv11_lib import *

def analyse(M, s, starts, labs, stats, check_int=True):
    r = len(starts)
    labof = [None] * M
    for i in range(r):
        a = starts[i]; b = starts[i + 1] if i + 1 < r else starts[0] + M
        for x in range(a, b): labof[x % M] = labs[i]
    # active boundaries: points b with label(b) != label(b-1)
    act = [b for b in range(M) if labof[b] != labof[(b - 1) % M]]
    lamx = [lam_i(l) if l is not None else 0 for l in labof]
    Var = sum(abs(lamx[b] - lamx[(b - 1) % M]) for b in act)
    # line from x0 = 0 (later re-based at a*)
    xs = [(t * s) % M for t in range(M)]
    wr0 = [labof[x] for x in xs]
    nong0 = [t for t in range(M) if wr0[t] is not None]
    w0 = [wr0[t] for t in nong0]
    p = len(w0)
    if p < 2: return None
    Dl, Q, D = delta(w0)
    if Dl <= 0: return None
    ids = [hash(b) for b in w0]
    if not primitive(w0): stats['nonprim'] += 1; return None
    li0 = [lam_i(b) for b in w0]
    astar = argmin_prefix(li0)
    t0 = nong0[astar]
    # re-base the rotation line at a*:  time u <-> point x_{t0+u}
    X = [xs[(t0 + u) % M] for u in range(M)]
    wr = [labof[x] for x in X]
    lr = [lamx[x] for x in X]
    Dr = [labof[x][1] if labof[x] is not None else 0 for x in X]
    nong = [u for u in range(M) if wr[u] is not None]
    pos = {u: i for i, u in enumerate(nong)}
    w = [wr[u] for u in nong]                 # IET word read from a*
    li = [lam_i(b) for b in w]
    nu = -sum(li)
    h = heights(li)
    if p <= 400 and p > 150 and h != heights_brute(li): stats['heights_impl'] += 1
    if h[0] != 0: stats['MINfail'] += 1
    # ---------- FACT H (IET positions) ----------
    W = [0]
    for x in li: W.append(W[-1] + x)
    mn = 0
    for u in range(p):
        mn = min(mn, W[u])
        if h[u] != W[u] - mn: stats['FACTH_eq'] += 1
    if min(W) < -nu: stats['FACTH_nu'] += 1
    if any(W[u] < -nu for u in range(p + 1)): stats['FACTH_nu'] += 1
    if any(W[u] < 0 for u in range(1, p)) : stats['neg_drift_seen'] += 1
    Dpre = [0]
    for b in w: Dpre.append(Dpre[-1] + b[1])
    for u in range(p):
        if h[u] > THI * Dpre[u]: stats['FACTH_theta'] += 1
    # ---------- ROT-1 ----------
    q = pow(s, -1, M)
    assert (X[0] + 1) % M == X[q % M]
    for u in range(M):
        if X[(u + q) % M] != (X[u] + 1) % M: stats['ROT1_shift'] += 1
    defects = [u for u in range(M) if wr[u] != wr[(u + q) % M]]
    actset = set(act)
    for u in defects:
        if (X[u] + 1) % M not in actset: stats['ROT1_defect_not_at_boundary'] += 1
    if len(defects) > len(act): stats['ROT1_count'] += 1
    stats['defects_eq_r'] += (len(defects) == len(act))
    # ---------- ROT-2 (all y), exact:  |M*blk - q*tot| <= M*Var ----------
    tot = sum(lamx)
    if M < 60:
        for qq in (q, q + M):
            for y in range(M):
                blk = sum(lamx[(y + i * s) % M] for i in range(qq))
                if abs(M * blk - qq * tot) > M * Var: stats['ROT2'] += 1
    else:
        PP = [0]
        for x in lr + lr: PP.append(PP[-1] + x)
        for u in range(M):
            blk = PP[u + q] - PP[u]
            if abs(M * blk - q * tot) > M * Var: stats['ROT2'] += 1
    # DK for a random integer function f (not only lambda)
    f = [random.randint(-50, 50) if random.random() < 0.1 else 0 for _ in range(M)]
    for i in range(1, M):
        if random.random() < 0.7: f[i] = f[i - 1]
    Vf = sum(abs(f[i] - f[i - 1]) for i in range(M))
    tf = sum(f)
    for y in range(0, M, max(1, M // 40)):
        blk = sum(f[(y + i * s) % M] for i in range(q))
        if abs(M * blk - q * tf) > M * Vf: stats['ROT2_f'] += 1
    # set identity {y + i s : i < q} = {y + ceil(jM/q) : j < q}
    y = random.randrange(M)
    A = sorted((y + i * s) % M for i in range(q)); B = sorted((y + -(-j * M // q)) % M for j in range(q))
    if A != B: stats['ROT2_set'] += 1
    # ---------- rotation-time FACT H and ROT-3 ----------
    Wr = [0]
    for x in lr: Wr.append(Wr[-1] + x)
    # h at rotation time u := h at the IET position of the first non-ghost time >= u (p -> a* => 0)
    hr = []
    nxt = None
    for u in range(M - 1, -1, -1):
        if wr[u] is not None: nxt = u
        hr.append(h[pos[nxt]] if nxt is not None else 0)
    hr.reverse()
    mn = 0
    for u in range(M):
        mn = min(mn, Wr[u])
        if hr[u] != Wr[u] - mn: stats['FACTH_rot'] += 1
    DrP = [0]
    for x in Dr: DrP.append(DrP[-1] + x)
    for u in range(M):
        if u + q < M:
            if hr[u + q] > hr[u] + 2 * Var: stats['ROT3'] += 1
            stats['rot3_slack_min'] = min(stats['rot3_slack_min'], tof(hr[u] + 2 * Var - hr[u + q]))
        else:
            # wrap: partner at u+q-M < u, height <= theta * D(line[0,u))
            if hr[u + q - M] > THI * DrP[u]: stats['ROT3_wrap'] += 1
    # tightness: does ROT-3 fail with Var instead of 2Var?
    if any(hr[u + q] > hr[u] + Var for u in range(M - q)): stats['rot3_needs_2Var'] += 1
    # ---------- Theorem ROT: stretches ----------
    L0 = L0_of(w)
    dmax = max(b[1] for b in w)
    dset = sorted(defects)
    sts = list(zip([0] + [d + 1 for d in dset], dset + [M]))
    if len(sts) > len(act) + 1: stats['stretch_count'] += 1
    cert = False; s_acc = 0; maxmarg = -1e300
    for (a, b) in sts:
        sw = sum(Dr[:a])
        up = next((u for u in range(a, b) if wr[u] is not None), None)
        if up is not None:
            V = [wr[u] for u in range(up, b) if wr[u] is not None]
            P1 = pos[up]; t2 = (up + q) % M
            if wr[t2] is None: stats['partner_ghost'] += 1; continue
            P2 = pos[t2]
            if P1 == P2: stats['same_pos'] += 1
            if len(V) >= p: stats['V_too_long'] += 1
            if any(w[(P1 + i) % p] != V[i] or w[(P2 + i) % p] != V[i] for i in range(len(V))): stats['V_not_repeat'] += 1
            DV = sum(bb[1] for bb in V)
            if DV != sum(Dr[a:b]): stats['DV'] += 1
            h1, h2 = h[P1], h[P2]
            if h1 > THI * sw: stats['h1'] += 1
            if up + q < M:
                if h2 > THI * sw + 2 * Var: stats['h2'] += 1
            else:
                if h2 > THI * sw: stats['h2wrap'] += 1
            marg = DV - L0 - tof(max(h1, h2))
            maxmarg = max(maxmarg, marg)
            if marg >= 0: cert = True
            # recursion step (must hold when stretch uncertified)
            if marg < 0 and not DV < L0 + tof(THI * sw + 2 * Var): stats['rec_step'] += 1
    # combinatorial stress: the recursion only uses L0 as a constant >= 0, so for EVERY L >= 0:
    #   (all stretches have DV < L + max(h1,h2))  =>  D < c_{r'}(L + 2Var + dmax).   Scan L.
    margs = []
    for (a, b) in sts:
        up = next((u for u in range(a, b) if wr[u] is not None), None)
        if up is None: continue
        P1 = pos[up]; P2 = pos[(up + q) % M]
        margs.append(sum(Dr[a:b]) - tof(max(h[P1], h[P2])))
    Lneed = max(margs) if margs else 0.0          # smallest L with no certified stretch is just above Lneed
    for kk in ('stress_setup', 'STRESS_VIOL'): stats.setdefault(kk, 0)
    stats.setdefault('stress_minratio', 1e300)
    for L in (max(Lneed, 0) + 1e-9, max(Lneed, 0) * 1.5 + 1, max(Lneed, 0) + D / 50):
        if not all(m < L for m in margs): stats['stress_setup'] += 1
        if not D < c_r(len(act)) * (L + tof(2 * Var) + dmax): stats['STRESS_VIOL'] += 1
        stats['stress_minratio'] = min(stats['stress_minratio'], c_r(len(act)) * (L + tof(2 * Var) + dmax) / D)
    c = L0 + tof(2 * Var) + dmax
    bound = c_r(len(act)) * c
    stats['n'] += 1
    if D >= bound:
        stats['hyp'] += 1
        if not cert: stats['THM_VIOL'] += 1
    if not cert and not D < bound: stats['THM_VIOL2'] += 1
    stats['cert'] += cert
    stats['maxratio'] = max(stats['maxratio'], D / bound)
    if check_int and p <= 70:
        stats['int_tested'] += 1
        if integral(w):
            stats['INTEGRAL'] += 1
            if cert: stats['INTEGRAL_but_cert'] += 1
    return True

def main():
    rng = random.Random(1111)
    stats = dict(n=0, nonprim=0, heights_impl=0, ROT2_f=0, stress_setup=0, STRESS_VIOL=0, stress_minratio=1e300, MINfail=0, FACTH_eq=0, FACTH_nu=0, FACTH_theta=0, FACTH_rot=0, neg_drift_seen=0,
                 ROT1_shift=0, ROT1_defect_not_at_boundary=0, ROT1_count=0, defects_eq_r=0, ROT2=0, ROT2_set=0,
                 ROT3=0, ROT3_wrap=0, rot3_needs_2Var=0, rot3_slack_min=1e300, stretch_count=0, partner_ghost=0,
                 same_pos=0, V_too_long=0, V_not_repeat=0, DV=0, h1=0, h2=0, h2wrap=0, rec_step=0, hyp=0,
                 THM_VIOL=0, THM_VIOL2=0, cert=0, maxratio=0.0, int_tested=0, INTEGRAL=0, INTEGRAL_but_cert=0)
    tries = 0
    while stats['n'] < 1600:
        tries += 1
        big = rng.random() < 0.4
        M = rng.randint(400, 900) if big else rng.randint(5, 200)
        s = rng.randint(1, M - 1)
        if gcd(s, M) != 1: continue
        r = rng.randint(2, 7)
        if r > M: continue
        starts = sorted(rng.sample(range(M), r))
        if big:
            pool = [rand_letter_mild(rng) for _ in range(rng.randint(2, 3))]
        else:
            pool = [rand_letter(rng) for _ in range(rng.randint(2, 4))]
        labs = [None if rng.random() < 0.25 else rng.choice(pool) for _ in range(r)]
        if all(l is None for l in labs): continue
        analyse(M, s, starts, labs, stats)
    for k, v in stats.items(): print(k, v)

if __name__ == '__main__':
    main()
