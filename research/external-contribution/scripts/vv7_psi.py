"""V7 tasks 3-4: Lemma PSI, type form, finite Kesten lemma, (321)-IET induced rotation, IET-k complexity/primitivity."""
import sys, os, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vv7_lib import *
from math import gcd

def psi_of(lams):
    p = len(lams); best = 0.0
    for i in range(p):
        s = 0.0
        for L in range(1, p):
            s += lams[(i + L - 1) % p]
            best = max(best, s)
    return best

def disc_lam(lams):
    p = len(lams); mu = sum(lams) / p; best = 0.0
    for i in range(p):
        s = 0.0
        for L in range(1, p):
            s += lams[(i + L - 1) % p] - mu
            best = max(best, abs(s))
    return best

def disc_type(word, a):
    p = len(word); f = word.count(a) / p; best = 0.0
    for i in range(p):
        s = 0.0
        for L in range(1, p):
            s += (1 if word[(i + L - 1) % p] == a else 0) - f
            best = max(best, abs(s))
    return best

def test_lemma_psi(rng, n=300):
    viol = 0; worst_low = 1e9; big = []
    for _ in range(n):
        k = rng.randint(2, 4)
        alph = []
        for _ in range(k):
            m = rng.randint(1, 8); mp = rng.randint(1, 3)
            alph.append(block(m, tuple(rng.randint(2, 5) for _ in range(mp))))
        p = rng.randint(3, 30)
        for _ in range(100):
            w = [rng.choice(alph) for _ in range(p)]
            Q, D, _ = compose(w)
            if (1 << D) > 3 ** Q:
                break
        else:
            continue
        lams = [lam(b) for b in w]
        ps = psi_of(lams); dl = disc_lam(lams); L = -sum(lams)   # = log2(1/(1-eps)) = p|mu|
        if not (dl - L - 1e-9 <= ps <= dl + 1e-9):
            viol += 1
        worst_low = min(worst_low, ps - (dl - L))
        # type form: psi <= min_c sum_a |lam_a - c| disc_a  (c over the lam values, piecewise linear in c)
        types = sorted(set(w))
        da = {a: disc_type(w, a) for a in types}
        tf = min(sum(abs(lam(a) - lam(c)) * da[a] for a in types) for c in types)
        if ps > tf + 1e-9:
            viol += 1
    return viol, worst_low

def counterexample_iff():
    a = block(2, (2, 2, 2)); b = block(1, (5,))      # lam -0.0752, -2.830 (both contracting)
    out = []
    for n in (5, 20, 80):
        w = [a] * n + [b] * n
        lams = [lam(x) for x in w]
        out.append((n, psi_of(lams), round(disc_lam(lams), 3), round(-sum(lams), 3)))
    return out

def kesten(rng, n=2000):
    worst = 0.0; viol = 0
    for _ in range(n):
        p = rng.randint(3, 120)
        s = rng.randint(1, p - 1)
        while gcd(s, p) != 1:
            s = rng.randint(1, p - 1)
        l = rng.randint(1, p - 1); a0 = rng.randint(0, p - 1)
        c = (l * pow(s, -1, p)) % p
        if c > p // 2:
            c -= p
        # disc over orbit segments of length 1..p-1 from all starts
        orbit = [(i * s) % p for i in range(p)]
        ind = [1 if ((x - a0) % p) < l else 0 for x in orbit]
        f = l / p; best = 0.0
        for i in range(p):
            t = 0.0
            for L in range(1, p):
                t += ind[(i + L - 1) % p] - f
                best = max(best, abs(t))
        if not best < abs(c):
            viol += 1
        worst = max(worst, best / abs(c))
    return viol, worst

def rot_coding_psi(rng, n=300):
    """k-arc rotation coding of types: psi < min_c sum_a |lam_a - c| |c_a|."""
    viol = 0; worst = 0.0
    for _ in range(n):
        p = rng.randint(5, 80); k = rng.randint(2, 4)
        s = rng.randint(1, p - 1)
        while gcd(s, p) != 1:
            s = rng.randint(1, p - 1)
        cuts = sorted(rng.sample(range(1, p), k - 1))
        bounds = [0] + cuts + [p]
        lens = [bounds[i + 1] - bounds[i] for i in range(k)]
        lams = [rng.uniform(-2, 1.5) for _ in range(k)]
        x0 = rng.randint(0, p - 1)
        typ = []
        for i in range(p):
            x = (x0 + i * s) % p
            for a in range(k):
                if bounds[a] <= x < bounds[a + 1]:
                    typ.append(a); break
        tot = sum(lams[a] * lens[a] for a in range(k))
        if tot >= 0:
            continue
        ca = []
        for a in range(k):
            c = (lens[a] * pow(s, -1, p)) % p
            if c > p // 2:
                c -= p
            ca.append(abs(c))
        bound = min(sum(abs(lams[a] - cc) * ca[a] for a in range(k)) for cc in lams)
        ps = psi_of([lams[a] for a in typ])
        if not ps < bound + 1e-12:
            viol += 1
        if bound > 0:
            worst = max(worst, ps / bound)
    return viol, worst

def iet3_check(rng, n=600):
    viol = 0; worst = 0.0; cnt = 0; cplx = 0
    for _ in range(n):
        n1, n2, n3 = rng.randint(1, 40), rng.randint(1, 40), rng.randint(1, 40)
        N1, N3 = n1 + n2, n2 + n3
        if gcd(N1, N3) != 1:
            continue
        p = n1 + n2 + n3; M = N1 + N3
        it = []; x = 0
        for _ in range(p):
            if x < n1:
                it.append(1); x += n2 + n3
            elif x < n1 + n2:
                it.append(2); x += n3 - n1
            else:
                it.append(3); x -= n1 + n2
        assert x == 0
        sub = []
        for c in it:
            sub += [1, 3] if c == 2 else [c]
        rot = []; y = 0
        for _ in range(M):
            rot.append(1 if y < N1 else 3); y = (y + N3) % M
        if sub != rot:
            viol += 1
        # psi with lam2 = lam1 + lam3, mean < 0
        l1 = rng.uniform(-2, 2); l3 = rng.uniform(-2, 2)
        if N1 * l1 + N3 * l3 >= 0:
            continue
        lams = [{1: l1, 2: l1 + l3, 3: l3}[c] for c in it]
        ps = psi_of(lams)
        if not ps < abs(l1 - l3) + 1e-12:
            viol += 1
        worst = max(worst, ps / abs(l1 - l3)); cnt += 1
        # P(L) <= 2L+1
        for L in range(1, p + 1):
            fs = set(tuple(it[(i + t) % p] for t in range(L)) for i in range(p))
            if len(fs) > 2 * L + 1:
                cplx += 1
    return viol, cplx, cnt, worst

def ietk_check(rng, n=400):
    """random integer k-IETs (any permutation): single cycle -> P(L) <= (k-1)L+1, itinerary primitive."""
    viol = 0; done = 0; tries = 0
    while done < n and tries < 200000:
        tries += 1
        k = rng.randint(2, 6)
        lens = [rng.randint(1, 15) for _ in range(k)]
        p = sum(lens)
        perm = list(range(k)); rng.shuffle(perm)        # output order of intervals
        starts = [sum(lens[:a]) for a in range(k)]
        newstart = {}
        pos = 0
        for a in perm:
            newstart[a] = pos; pos += lens[a]
        T = [0] * p; lab = [0] * p
        for a in range(k):
            for x in range(starts[a], starts[a] + lens[a]):
                T[x] = x - starts[a] + newstart[a]; lab[x] = a
        x = 0; it = []
        for i in range(p):
            it.append(lab[x]); x = T[x]
            if x == 0 and i < p - 1:
                break
        if len(it) != p or x != 0:
            continue
        done += 1
        for L in range(1, p + 1):
            fs = set(tuple(it[(i + t) % p] for t in range(L)) for i in range(p))
            if len(fs) > (k - 1) * L + 1:
                viol += 1
        rots = set(tuple(it[i:] + it[:i]) for i in range(p))
        if len(rots) != p:
            viol += 1
    return viol, done

if __name__ == "__main__":
    rng = random.Random(11)
    print("Lemma PSI (Disc-|lam(w)| <= psi <= Disc) + type form, 300 random words: violations, min(psi-(Disc-|lam w|)):", test_lemma_psi(rng))
    print("counterexample to 'p|mu|<1 / psi bounded iff Disc bounded' (n, psi, Disc, |lam(w)|):", counterexample_iff())
    print("finite Kesten, 2000 random arcs: violations, max disc/|c|:", kesten(rng))
    print("k-arc rotation psi bound, random: violations, max psi/bound:", rot_coding_psi(rng))
    print("(321)-IET induced rotation + psi < |l1-l3| + P(L)<=2L+1: (viol, cplx viol, n psi tests, max ratio):", iet3_check(rng))
    print("IET-k complexity/primitivity: (violations, IETs tested):", ietk_check(rng))
