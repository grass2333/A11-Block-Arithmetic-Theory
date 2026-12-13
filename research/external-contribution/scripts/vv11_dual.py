"""vv11_dual.py -- V11 independent tests of C6 sec. 2: Lemma D1 (chains), D2 (dual weights), D3 (induction
invariance), Theorem DUAL (A-side, B-side) and the refined (deep local minima) form.  Exact scaled-integer lambdas."""
import sys, os, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from math import gcd, log2
from vv11_lib import *

def rand_iet(rng, k, p):
    while True:
        cuts = sorted(rng.sample(range(1, p), k - 1))
        ls = [b - a for a, b in zip([0] + cuts, cuts + [p])]
        bot = list(range(k)); rng.shuffle(bot)
        if any(set(bot[:j]) == set(range(j)) for j in range(1, k)): continue
        tstart = [sum(ls[:a]) for a in range(k)]
        bstart = {}; c = 0
        for a in bot: bstart[a] = c; c += ls[a]
        T = [0] * p; let = [0] * p
        for a in range(k):
            for x in range(tstart[a], tstart[a] + ls[a]):
                T[x] = x - tstart[a] + bstart[a]; let[x] = a
        x = 0; n = 0
        while True:
            x = T[x]; n += 1
            if x == 0: break
        if n == p: return T, let, ls, tstart

def run_one(rng, k, p, letters, st):
    T, let, ls, tstart = rand_iet(rng, k, p)
    cutpts = [tstart[a + 1] - 1 for a in range(k - 1)]          # right ends of I_1..I_{k-1}
    S = set(cutpts) | {p - 1}
    # orbit of 0
    orb = [0]
    for _ in range(p - 1): orb.append(T[orb[-1]])
    w0 = [letters[let[x]] for x in orb]
    Dl, Q, D = delta(w0)
    if Dl <= 0: return False
    if not primitive(w0): st['nonprim'] += 1; return False
    li0 = [lam_i(b) for b in w0]
    a0 = argmin_prefix(li0)
    X = orb[a0:] + orb[:a0]                         # line from a*
    time = {x: u for u, x in enumerate(X)}
    w = [letters[let[x]] for x in X]
    li = [lam_i(b) for b in w]; tot = sum(li); nu = -tot
    Dw = [b[1] for b in w]
    DP = [0]
    for d in Dw: DP.append(DP[-1] + d)
    W = [0]
    for x in li: W.append(W[-1] + x)
    h = heights(li)
    if h[0] != 0: st['MIN'] += 1
    # ---------------- D1 ----------------
    for x in range(p - 1):
        if x not in S and T[x + 1] != T[x] + 1: st['D1_adj'] += 1
    Tinv = {T[x]: x for x in range(p)}
    if Tinv[p - 1] not in cutpts: st['D1_pm1'] += 1
    rho = {x: (time[x + 1] - time[x]) % p for x in range(p - 1)}
    for x in range(p - 1):
        if x not in S and rho[T[x]] != rho[x]: st['D1_rho'] += 1
    # chains: arcs of times ending at the times of special points
    stimes = sorted(time[x] for x in S)
    chains = {}   # cut point -> list of times (cyclic arc ending at its time)
    for i, tt in enumerate(stimes):
        prev = stimes[i - 1]
        arc = [(prev + 1 + j) % p for j in range(((tt - prev - 1) % p) + 1)]
        chains[X[tt]] = arc
    if len(chains[p - 1]) != 1: st['D1_pm1_singleton'] += 1
    rhoj = {}; deltaj = {}
    covered = []
    for c in cutpts:
        arc = chains[c]
        rs = set(rho[X[t]] for t in arc)
        if len(rs) != 1: st['D1_const'] += 1
        rj = rho[c]; rhoj[c] = rj
        ds = set()
        for t in arc:
            ds.add(sum(li[(t + i) % p] for i in range(rj)))
        if len(ds) != 1: st['D2_const'] += 1
        deltaj[c] = ds.pop()
        # common forward word w[t, end) and adjacency up to the end
        end = time[c]
        for t in arc[:3] + arc[-2:]:
            L = (end - t) % p
            for i in range(L + 1):
                if X[(t + i) % p] + 1 != X[(t + rj + i) % p]: st['D1_pair'] += 1; break
            if any(w[(t + i) % p] != w[(t + rj + i) % p] for i in range(L)): st['D1_word'] += 1
        covered += [(t + rj) % p for t in arc]
    if sorted(covered) != sorted(u for u in range(p) if u != time[0]): st['D1_Bpartition'] += 1
    # ---------------- D2 centred ----------------
    Phi = [p * W[u] - u * tot for u in range(p)]          # p * phi(X[u])
    for x in range(p - 1):
        j = None
        for c in cutpts:
            pass
    chain_of = {}
    for c in cutpts:
        for t in chains[c]: chain_of[X[t]] = c
    for x in range(p - 1):
        c = chain_of[x]
        if Phi[time[x + 1]] - Phi[time[x]] != p * deltaj[c] + nu * rhoj[c]: st['D2_centred'] += 1
    # ---------------- D3 (one random induction interval) ----------------
    P = rng.randint(2, p - 1)
    Tind = {}; wsum = {}
    for y in range(P):
        z = T[y]; s_ = lam_i(letters[let[y]])
        while z >= P: s_ += lam_i(letters[let[z]]); z = T[z]
        Tind[y] = z; wsum[y] = s_
    for y in range(P - 1):
        z = y; s_ = 0; n = 0
        while True:
            s_ += wsum[z]; z = Tind[z]; n += 1
            if z == y + 1: break
            if n > P: st['D3_noreach'] += 1; break
        if s_ != deltaj[chain_of[y]]: st['D3_delta'] += 1
    # induced chains lie in T-chains: y non-cut for the induced map (same return word, T_ind(y+1) = T_ind(y)+1)
    def retword(y):
        z = y; ws = [let[z]]; z = T[z]
        while z >= P: ws.append(let[z]); z = T[z]
        return ws
    for y in range(P - 1):
        if Tind[y + 1] == Tind[y] + 1 and retword(y) == retword(y + 1) and Tind[y] <= P - 2:
            st['D3_pairs'] = st.get('D3_pairs', 0) + 1
            if chain_of[Tind[y]] != chain_of[y]: st['D3_chain'] = st.get('D3_chain', 0) + 1
    # ---------------- Theorem DUAL ----------------
    L0 = L0_of(w); dmax = max(b[1] for b in w)
    Astar = max(max(deltaj[c] + nu, 0) for c in cutpts)
    Bstar = max(max(-deltaj[c], 0) for c in cutpts)
    # e_j bounds
    ej = {c: Fr(p * deltaj[c] + nu * rhoj[c], p) for c in cutpts}
    if Astar > max(max(ej[c], 0) for c in cutpts) + nu: st['Astar_e'] += 1
    if Bstar > max(max(-ej[c], 0) for c in cutpts) + nu: st['Bstar_e'] += 1
    res = {}
    for side in ('A', 'B'):
        if side == 'A':
            spec = sorted(time[x] for x in S)
        else:
            spec = sorted([time[c + 1] for c in cutpts] + [time[0]])
        sts = list(zip([0] + [t + 1 for t in spec], spec + [p]))
        if len(sts) > k + 1: st['nstretch'] += 1
        cert = False; margs = []
        for (a, b) in sts:
            if a >= b: continue
            x = X[a]
            s_ = DP[a]
            if h[a] > THI * s_: st['h_first'] += 1
            if side == 'A':
                c = chain_of[x]; r_ = rhoj[c]; t2 = a + r_; cost = max(deltaj[c] + nu, 0)
                later = t2 < p; t2 %= p
            else:
                c = chain_of[x - 1]; r_ = rhoj[c]; t2 = a - r_; cost = max(-deltaj[c], 0)
                later = t2 < 0; t2 %= p
            if any(w[a + i] != w[(t2 + i) % p] for i in range(b - a)): st['word_' + side] += 1
            if b - a >= p: st['Vlong'] += 1
            if later:
                if h[t2] > h[a] + cost: st['h_partner_' + side] += 1
                if side == 'A' and h[t2] > h[a] + max(deltaj[c], 0): st['A_nu_term_needed'] = st.get('A_nu_term_needed', 0) + 1
            else:
                if t2 >= a: st['earlier_' + side] += 1
                if h[t2] > THI * s_: st['h_partner_early_' + side] += 1
            DV = DP[b] - DP[a]
            if DV >= L0 + tof(max(h[a], h[t2])): cert = True
            margs.append(DV - tof(max(h[a], h[t2])))
        cst = tof(Astar if side == 'A' else Bstar)
        Ln = max(margs + [0.0])
        for L in (Ln + 1e-9, 1.5 * Ln + 1, Ln + D / 50):
            if not D < c_r(k) * (L + cst + dmax): st['STRESS_VIOL_' + side] += 1
            st['stress_minratio'] = min(st['stress_minratio'], c_r(k) * (L + cst + dmax) / D)
        bound = c_r(k) * (L0 + tof(Astar if side == 'A' else Bstar) + dmax)
        if not cert and not D < bound: st['DUAL_VIOL_' + side] += 1
        if D >= bound: st['hyp_' + side] += 1
        st['cert_' + side] += cert
        res[side] = cert
    # ---------------- refined form ----------------
    Cset = set(time[x] for x in S) | set(time[c + 1] for c in cutpts) | {time[0]}
    thr = set()
    for c in cutpts: thr.add((p - rhoj[c]) % p); thr.add(rhoj[c] % p)
    pieces = []; cur = None
    for u in range(p):
        if u in Cset:
            if cur is not None: pieces.append((cur, u)); cur = None
            continue
        if cur is None: cur = u
        elif u in thr: pieces.append((cur, u)); cur = u
    if cur is not None: pieces.append((cur, p))
    ncuts = len(Cset) + len(thr)
    if ncuts > 4 * k: st['refined_ncuts'] += 1
    if len(pieces) > 4 * k + 1: st['refined_npieces'] += 1
    for Th in (0, Astar // 2, Bstar // 2, min(Astar, Bstar), int(rng.random() * (Astar + Bstar + 1))):
        good_cert = False; Dbad = 0; gm = []
        for (a, b) in pieces:
            x = X[a]; s_ = DP[a]
            cA = chain_of[x]; tA = a + rhoj[cA]; laterA = tA < p; tA %= p
            cB = chain_of[x - 1]; tB = a - rhoj[cB]; laterB = tB < 0; tB %= p
            # partners must be constant over the piece (thresholds cut)
            for u in (b - 1,):
                if (u + rhoj[chain_of[X[u]]] < p) != laterA or chain_of[X[u]] != cA: st['refined_Aconst'] += 1
                if (u - rhoj[chain_of[X[u] - 1]] < 0) != laterB or chain_of[X[u] - 1] != cB: st['refined_Bconst'] += 1
            costA = deltaj[cA] + nu; costB = -deltaj[cB]
            bad = laterA and laterB and costA > Th and costB > Th
            DV = DP[b] - DP[a]
            if bad: Dbad += DV; continue
            # good: some partner obeys h <= theta s + Th
            okA = (not laterA and h[tA] <= THI * s_) or (laterA and costA <= Th and h[tA] <= h[a] + max(costA, 0))
            okB = (not laterB and h[tB] <= THI * s_) or (laterB and costB <= Th and h[tB] <= h[a] + max(costB, 0))
            if not (okA or okB): st['refined_good'] += 1
            if any(w[a + i] != w[(tA + i) % p] or w[a + i] != w[(tB + i) % p] for i in range(b - a)): st['refined_word'] += 1
            if DV >= L0 + tof(min(max(h[a], h[tA]), max(h[a], h[tB]))): good_cert = True
            gm.append(DV - tof(min(max(h[a], h[tA]), max(h[a], h[tB]))))
        bnd = c_r(4 * k) * (L0 + tof(Th) + dmax) + (1 + THETA) ** (4 * k + 1) * Dbad
        bnd2 = c_r(4 * k) * (L0 + tof(Th) + dmax) + (1 + THETA) ** (4 * k) * Dbad
        if not good_cert and not D < bnd: st['REFINED_VIOL'] += 1
        if not good_cert and not D < bnd2: st['REFINED_VIOL_sharp'] += 1
        # stress with L in place of L0 (sharp exponent 4k, and with the actual number of pieces n: c_{n-1}, (1+th)^{n-1})
        Ln = max(gm + [0.0]) + 1e-9
        npc = ncuts + 1          # pieces incl. empty ones (each excluded cut letter costs <= dmax)
        b3 = c_r(npc - 1) * (Ln + tof(Th) + dmax) + (1 + THETA) ** (npc - 1) * Dbad
        if not D < b3: st['STRESS_REFINED_VIOL'] += 1
    if p <= 60:
        st['int_tested'] += 1
        if integral(w): st['INTEGRAL'] += 1
    st['n'] += 1
    st['Astar_over_D'].append(tof(Astar) / D); st['Bstar_over_D'].append(tof(Bstar) / D)
    return True

def main():
    rng = random.Random(1166)
    keys = ['n', 'nonprim', 'MIN', 'D1_adj', 'D1_pm1', 'D1_rho', 'D1_pm1_singleton', 'D1_const', 'D2_const', 'D1_pair',
            'D1_word', 'D1_Bpartition', 'D2_centred', 'D3_noreach', 'D3_delta', 'Astar_e', 'Bstar_e', 'nstretch',
            'h_first', 'word_A', 'word_B', 'Vlong', 'h_partner_A', 'h_partner_B', 'earlier_A', 'earlier_B',
            'h_partner_early_A', 'h_partner_early_B', 'DUAL_VIOL_A', 'DUAL_VIOL_B', 'hyp_A', 'hyp_B', 'cert_A', 'cert_B',
            'refined_ncuts', 'refined_npieces', 'refined_Aconst', 'refined_Bconst', 'refined_good', 'refined_word',
            'REFINED_VIOL', 'REFINED_VIOL_sharp', 'int_tested', 'INTEGRAL', 'STRESS_VIOL_A', 'STRESS_VIOL_B',
            'STRESS_REFINED_VIOL', 'stress_minratio']
    st = {kk: 0 for kk in keys}; st['stress_minratio'] = 1e300; st['Astar_over_D'] = []; st['Bstar_over_D'] = []
    bykp = {}
    while st['n'] < 1500:
        k = rng.randint(3, 6)
        mild = rng.random() < 0.5
        p = rng.randint(k + 2, 400 if mild else 120)
        letters = []
        while len(letters) < k:
            b = rand_letter_mild(rng) if mild else rand_letter(rng)
            if b not in letters: letters.append(b)
        if run_one(rng, k, p, letters, st):
            bykp[k] = bykp.get(k, 0) + 1
    for kk in keys: print(kk, st[kk])
    for kk in ('D3_pairs', 'D3_chain', 'A_nu_term_needed'): print(kk, st.get(kk, 0))
    import statistics
    print('median A*/D', statistics.median(st['Astar_over_D']), 'median B*/D', statistics.median(st['Bstar_over_D']))
    print('by k', bykp)

if __name__ == '__main__':
    main()
