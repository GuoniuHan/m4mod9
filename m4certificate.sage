# m4certificate.sage -- certificate program of the paper "A finite automaton for the Hankel determinants modulo 9 of 3-Mahler products"
# (G.-N. Han).  Standalone SageMath script.
#
#   sage m4certificate.sage                   the examples: Corollary 1.3 and Examples 5.3, 5.4, 5.5   (a few seconds)
#   sage m4certificate.sage tables [cpus=N]   Theorem 6.1: all the classes of rho modulo 9 of small degree (N processes, default 8)
#
# Notation of the paper.  rho in Z[x], rho(0) = 1, G = prod_k rho(x^(3^k)) = sum_m g_m x^m, and f_sigma = sum_m g_(m+sigma) x^m, that is,
# f_0 = G, f_1 = (G-1)/x, f_(-1) = xG.  u_sigma = sum_m gbar_(m+sigma) z^(-m-1) = [0; a_1, a_2, ...] over K = F_3, with the convergent
# denominators q_j, d_j = deg a_j, s_j = deg q_j.  L(sum_t P_t z^t) = sum_t P_t g_t (g_t = 0 for t < 0).  For a gap after s_j (d_(j+1) >= 2),
# Lambda_j = L(z^sigma Q^2) mod 9, where Q is a lift of q_j.  The LAW (1.5) is: v_3(H_n(f_sigma)) = [n is a gap] for every n >= s_1.
# Theorem 1.1(iii): the law holds iff d_j <= 3 for j >= 2 and Lambda_j != 0 mod 9 for every gap after s_j, j >= 1.
#
# What the program does for a given rho:
#   1. continued_fraction(): the partial quotients a_j; the period is proved by a repeated complete quotient (Section 2.3);
#   2. Lambda_j for j < j_0 + 2l, from the definition.  If one of them is 0 mod 9, the law is false (Theorem 1.1);
#   3. otherwise the automaton of Theorem 1.2: the matrices M_0, M_1, M_2 over Z/9, the vector V_0 and the forms phi_c of Section 4.4, with
#      Lambda_(c+lk) = phi_c(V_k), V_(3k+e) = M_e V_k; the reduction of Remark 4.5 (V_k is replaced by the shorter vector y_k); and the finite
#      orbit {y_k : k >= 1}.  The law holds iff no phi_c vanishes on the orbit.
# All computations are exact, and every identity used is checked by an assert.
import sys, time, itertools, multiprocessing
import numpy as np

K = GF(3)
Kz = PolynomialRing(K, 'z')
Zz = PolynomialRing(ZZ, 'z')


# ---------------------------------------------------------------- the continued fraction of u_sigma (Section 2)
def continued_fraction(rhobar, sigma):
    """(pre, per): the partial quotients a_1, a_2, ... are those of pre, followed by per repeated.  None if rhobar is a square.
    With rho* = z^d rhobar(1/z), d = deg rhobar, one has (z^sigma u_0)^2 = z^(d-2+2 sigma)/rho*, so z^sigma u_0 = sqrt(D)/Q for
    Q = z^e rho*, D = z^(d-2+2 sigma+2e) rho*.  The program runs through the complete quotients (P + sqrt(D))/Q of this series; its polynomial
    part (0, or 1 if sigma = 1) is left out, since z^sigma u_0 - u_sigma is that polynomial."""
    if rhobar.is_square():
        return None
    z = Kz.gen()
    d = rhobar.degree()
    star = rhobar.reverse()
    e = max(0, 2 - 2 * sigma - d)
    D, Q, P = z ** (d - 2 + 2 * sigma + 2 * e) * star, z ** e * star, Kz(0)
    assert D % Q == 0 and D.degree() % 2 == 0 and D.leading_coefficient() == 1
    h = D.degree() // 2
    root = PowerSeriesRing(K, 't', default_prec=h + 2)(D.reverse()).add_bigoh(h + 1).sqrt()
    if root[0] != 1:
        root = -root
    root = Kz([root[h - i] for i in range(h + 1)])      # the polynomial part of sqrt(D)
    A, seen, first = [], {}, True
    while True:
        a = (P + root) // Q
        if not first:
            if (P, Q) in seen:
                j = seen[(P, Q)]
                return A[:j], A[j:]
            seen[(P, Q)] = len(A)
            A.append(a)
        first = False
        P = a * Q - P
        assert (D - P ** 2) % Q == 0
        Q = (D - P ** 2) // Q


def lift(p):
    """The lift with coefficients -1, 0, 1 of a polynomial over F_3."""
    return Zz([-1 if c == 2 else int(c) for c in p.list()])


def arr(P):
    """The coefficients modulo 9 of an integer polynomial."""
    return np.array([int(c) % 9 for c in P.list()] or [0], dtype=np.int64)


class Expansion:
    """Everything which depends only on rhobar and sigma."""
    def __init__(self, rhobar, sigma):
        self.sigma = sigma
        cf = continued_fraction(rhobar, sigma)
        self.square = cf is None
        if self.square:
            return
        self.pre, self.per = cf
        l, j0 = len(self.per), max(1, len(self.pre))                    # a_(i+l) = a_i for i > j0, j0 >= 1
        self.l, self.j0 = l, j0
        A = list(self.pre)
        while len(A) < j0 + 2 * l:
            A += self.per
        self.d = [None] + [a.degree() for a in A]                       # d[j] = deg a_j
        self.maxd = max(self.d[2:j0 + l + 1])                           # the largest d_j with j >= 2
        self.gaps = [j for j in range(1, j0 + 2 * l) if self.d[j + 1] >= 2]
        self.classes = [c for c in self.gaps if j0 <= c < j0 + l]       # the gap classes
        self.A = A
        self.ready = False

    def prepare(self):
        """The convergent denominators, the squares of their lifts, and the polynomials of (4.7)."""
        if self.ready:
            return
        q = {-1: Kz(0), 0: Kz(1)}
        for j in range(1, self.j0 + 2 * self.l):
            q[j] = self.A[j - 1] * q[j - 1] + q[j - 2]
        self.q = q
        self.s = {j: q[j].degree() for j in q if j >= 0}
        self.Qsq = {j: arr(lift(q[j]) ** 2) for j in self.gaps}
        self.X = {}
        for c in self.classes:
            Q1, Q0 = lift(q[c + self.l]), lift(q[c])
            self.X[c] = [arr(Q1 * Q1), arr(2 * Q1 * Q0), arr(Q0 * Q0)]
        M = identity_matrix(Kz, 2)
        for i in range(self.j0 + 1, self.j0 + self.l + 1):
            M = M * matrix(Kz, [[self.A[i - 1], 1], [1, 0]])
        tau, Delta = M.trace(), M.det()
        ab = [(Kz(0), Kz(1))]                                           # (alpha_k, beta_k)
        for k in range(5):
            al, be = ab[-1]
            ab.append((tau * al + be, -Delta * al))
        hat = [(lift(al), lift(be)) for al, be in ab]
        self.Y = []                                                     # Y[e][i][j]: the nine polynomials of (4.7)
        for e in range(3):
            (a1, b1), (a0, b0) = hat[3 + e], hat[e]
            self.Y.append([[a1 * a1, 2 * a1 * a0, a0 * a0], [a1 * b1, a1 * b0 + a0 * b1, a0 * b0], [b1 * b1, 2 * b1 * b0, b0 * b0]])
        self.degY = max(P.degree() for Ye in self.Y for row in Ye for P in row)
        self.ready = True


def g_coefficients(rho, N):
    """g_0, ..., g_(N-1) modulo 9, by g_m = sum_(i = m mod 3) c_i g_((m-i)/3)."""
    g = [1] + [0] * (N - 1)
    for m in range(1, N):
        g[m] = sum(rho[i] * g[(m - i) // 3] for i in range(m % 3, min(len(rho) - 1, m) + 1, 3)) % 9
    return g


# ---------------------------------------------------------------- submodules of (Z/9)^N (Howell form), for Remark 4.5
class Submodule:
    """A submodule of (Z/9)^N, given by rows with distinct pivots; a pivot is 1 or 3, and 3h is in the span of the rows with later pivots
    when the pivot of h is 3."""
    def __init__(self):
        self.row = {}
        self.inserted = []

    def reduce(self, v):
        v = v % 9
        coef = {}
        while v.any():
            p = int(np.flatnonzero(v)[0])
            h = self.row.get(p)
            if h is None or (h[p] == 3 and v[p] % 3):
                return v, coef, p
            k = int(v[p]) // int(h[p])
            v = (v - k * h) % 9
            coef[p] = (coef.get(p, 0) + k) % 9
        return v, coef, None

    def insert(self, v):
        stack = [v]
        while stack:
            w, _, p = self.reduce(stack.pop())
            if p is None:
                continue
            a = int(w[p])
            w = (w * (pow(a, -1, 9) if a % 3 else a // 3)) % 9          # the pivot becomes 1 or 3
            old = self.row.get(p)
            self.row[p] = w
            self.inserted.append(w)
            if w[p] == 3:
                stack.append(3 * w % 9)
            if old is not None:
                stack.append(old)


# ---------------------------------------------------------------- the automaton (Section 4)
class Automaton:
    """Theorem 1.2 for rho and an Expansion E of (rhobar, sigma): the reduced data T_e, F_c, y_0 of Remark 4.5."""
    def __init__(self, rho, E):
        E.prepare()
        r, sigma, S3 = len(rho) - 1, E.sigma, range(3)
        lo = min(sigma, -((r + 1) // 2))                                # the window W = [lo, hi] of (4.6)
        hi = max([(E.degY + 1) // 2] + [sigma + 2 * E.s[c + E.l] for c in E.classes])
        assert lo <= sigma and 2 * lo <= -r and 2 * hi >= E.degY
        n = hi - lo + 1
        t = np.arange(lo, hi + 1)
        index = 3 * t[None, :] - t[:, None]                             # C(z^t Y) = sum_t' [z^(3t'-t)](Y rho(1/z)) z^t'
        Ms = []
        for e in S3:
            M = np.zeros((3 * n, 3 * n), dtype=np.int64)
            for i in S3:
                for j in S3:
                    Yr = np.convolve(arr(E.Y[e][i][j]), np.array(rho[::-1], dtype=np.int64)) % 9   # exponents -r, ..., deg Y
                    ok = (index >= -r) & (index < len(Yr) - r)
                    M[i * n:(i + 1) * n, j * n:(j + 1) * n][ok] = Yr[index[ok] + r]
            Ms.append(M)
        g = g_coefficients(rho, hi + 1)
        V0 = np.array([0] * (2 * n) + [g[a] if a >= 0 else 0 for a in t], dtype=np.int64)
        phi = {}
        for c in E.classes:
            v = np.zeros(3 * n, dtype=np.int64)
            for i in S3:
                X = E.X[c][i]
                v[i * n + sigma - lo:i * n + sigma - lo + len(X)] = X
            phi[c] = v
        self.size = 3 * n
        # Remark 4.5: the module O generated by the forms phi_c M_(e_1) ... M_(e_m)
        O = Submodule()
        for v in phi.values():
            O.insert(v)
        i = 0
        while i < len(O.inserted):
            for M in Ms:
                O.insert(O.inserted[i].dot(M) % 9)
            i += 1
        piv = sorted(O.row)
        H = np.array([O.row[p] for p in piv])

        def express(v):
            _, coef, p = O.reduce(v)
            assert p is None
            x = np.array([coef.get(p, 0) for p in piv], dtype=np.int64)
            assert ((x.dot(H) - v) % 9 == 0).all()                      # the identity v = sum_i x_i h_i
            return x
        self.T = [np.array([express(h.dot(M) % 9) for h in H]) for M in Ms]
        self.F = {c: express(phi[c]) for c in phi}
        self.y0 = H.dot(V0) % 9
        self.dim = len(piv)

    def orbit(self):
        """The orbit {y_k : k >= 1}, as a list."""
        orb, seen = [], set()
        todo = [self.T[1].dot(self.y0) % 9, self.T[2].dot(self.y0) % 9]
        while todo:
            y = todo.pop()
            if y.tobytes() not in seen:
                seen.add(y.tobytes())
                orb.append(y)
                todo += [T.dot(y) % 9 for T in self.T]
        return orb

    def check_output(self, c, start, trans, out):
        """Proves that Lambda_(c+lk) mod 9 is out[state], for every k >= 0, where the state is reached from start by reading the digits of k from
        the most significant one, with the transitions trans[(state, digit)]: runs through all the reachable pairs (y_k, state)."""
        seen, todo = set(), [(self.y0, start)]
        while todo:
            y, s = todo.pop()
            if (y.tobytes(), s) in seen:
                continue
            seen.add((y.tobytes(), s))
            assert self.F[c].dot(y) % 9 == out[s]
            todo += [(self.T[e].dot(y) % 9, trans[(s, e)]) for e in range(3)]
        return len(seen)


def direct_Lambda(rho, E, jmax):
    """{j: Lambda_j mod 9} for the gaps after s_j, 1 <= j < jmax, from the definition (1.4)."""
    E.prepare()
    js = [j for j in E.gaps if j < jmax]
    if not js:
        return {}
    N = max(len(E.Qsq[j]) for j in js)
    g = g_coefficients(rho, N + 1)
    f = np.array([g[m + E.sigma] if m + E.sigma >= 0 else 0 for m in range(N)], dtype=np.int64)
    return {j: int(E.Qsq[j].dot(f[:len(E.Qsq[j])]) % 9) for j in js}


def law(rho, E):
    """Is the law (1.5) true for rho?  (E: the Expansion of (rhobar, sigma), with all d_j <= 3 for j >= 2.)"""
    rho = [int(c) for c in rho]
    assert not E.square and E.maxd <= 3
    if 0 in direct_Lambda(rho, E, E.j0 + 2 * E.l).values():
        return False
    if not E.classes:
        return True
    a = Automaton(rho, E)
    return all(a.F[c].dot(y) % 9 for y in a.orbit() for c in E.classes)


# ---------------------------------------------------------------- the examples
def show(p):
    return '[' + ','.join(str(c) for c in p) + ']'


def example(name, rho, sigma, pre, per, Lam):
    series = {0: 'G', 1: '(G-1)/x', -1: 'xG'}[sigma]
    E = Expansion(Kz(rho), sigma)
    assert [a.degree() for a in E.pre] == pre and [a.degree() for a in E.per] == per
    direct = direct_Lambda(rho, E, E.j0 + E.l)
    assert direct == Lam and law(rho, E)
    a = Automaton(rho, E)
    print('%s: rho = %s, f = %s' % (name, show(rho), series))
    print('   degrees of the partial quotients: %s, then the period %s' % (show(pre), show(per)))
    print('   Lambda_j mod 9 for the gap classes: %s' % ', '.join('Lambda_%d = %d' % jl for jl in sorted(direct.items())))
    print('   reduced automaton: %d generators instead of %d coordinates, orbit of %d element(s)' % (a.dim, a.size, len(a.orbit())))
    print('   the law (1.5) holds: OK', flush=True)
    return E, a


def constant(a, c, v):
    a.check_output(c, 'a', {('a', e): 'a' for e in range(3)}, {'a': v})


def run_examples():
    E, a = example('Corollary 1.3', [1, 0, 1, 1], -1, [2], [1, 2], {2: 6})
    z = Kz.gen()
    assert E.A[:3] == [z ^ 2 - 1, -(z + 1), -(z ^ 2 - 1)]
    a.check_output(2, 'a', {(x, e): {0: 'a', 1: 'b', 2: x}[e] for x in 'ab' for e in range(3)}, {'a': 6, 'b': 3})
    print('   Lambda_(2+2k) is the output of the automaton with the states a, b of Section 5.2: OK')
    E, a = example('Example 5.3', [1, 1, -2, 1, 1, -2], 0, [1], [2, 1, 2, 1], {1: 6, 3: 3})
    constant(a, 1, 6), constant(a, 3, 3)
    print('   Lambda_(1+4k) = 6, Lambda_(3+4k) = 3 for every k: OK')
    E, a = example('Example 5.4', [1, -3, -2, -2], 1, [2], [1, 1, 1, 1, 1, 2, 2] * 2, {6: 3, 7: 6, 13: 3, 14: 6})
    for c, v in ((6, 3), (7, 6), (13, 3), (14, 6)):
        constant(a, c, v)
    print('   Lambda_(c+14k) = 3, 6, 3, 6 for c = 6, 7, 13, 14 and every k: OK')
    example('Example 5.5', [1, -2, 1, 1, 0, 3], 1, [1], [1, 1, 3, 1, 1, 1, 1, 1, 1, 3, 1, 1, 1, 1], {3: 6, 10: 3})
    E = Expansion(Kz([1, 1, 1, 1]), 1)
    assert direct_Lambda([1, 1, 1, 1], E, 4)[3] == 0
    print('   and Lambda_3 = 0 for rho = [1,1,1,1]: OK')
    print('all the examples are certified')


# ---------------------------------------------------------------- Theorem 6.1
def cond_ii(c, m):          # c = (c_0, ..., c_5) modulo 9, m = c modulo 3
    return m[1:4] in ((0, 1, 1), (0, 1, 2)) and ((c[1] == 0 and c[3] in (1, 4, 5, 8)) or (c[1] in (3, 6) and c[3] in (2, 7)))


def cond_iii(c, m):
    for eps in (1, -1):
        e = eps % 3
        if m[1:] == (0, 1, e, 0, 0) and (eps * c[3] + c[4]) % 9 != 7:                                     # (a)
            return True
        if m[1:] == (0, 1, e, 1, 0) and (eps * (c[1] + c[3])) % 9 != 1:                                   # (b)
            return True
        if m[1:] == (e, 1, -eps % 3, 1, 0) and (eps * (c[1] - c[3]) - c[4]) % 9 != 7:                     # (c)
            return True
    return False


def cond_iv(c, m):
    for eps in (1, -1):
        e, f = eps % 3, -eps % 3
        if m[1:] in ((e, 1, 1, 0, 0), (e, 1, 2, 0, 0)) and c[5] == 3 * eps % 9 and (eps * c[1] + c[2]) % 9 == 8:       # (A)
            return True
        for eta in (1, -1):
            if m[1:] == (0, eta % 3, e, 1, -eta * eps % 3) and c[1] == -3 * eps % 9:                      # (B)
                return True
        if m[1:] == (e, 1, e, 1, e) and (eps * (c[1] - c[3] - c[5]) + c[2] - c[4]) % 9 == 8 and (eps * c[1] + c[2]) % 9 != 2:   # (C)
            return True
        if m[1:] == (e, 2, f, 2, e) and (eps * (c[1] - c[3]) + c[4]) % 9 == 4 and (eps * (c[3] - c[5])) % 9 != 4 \
                and (c[2] - eps * c[5]) % 9 != 7:                                                         # (D)
            return True
    return False


def twenty():
    """The polynomials of Theorem 6.1(i)."""
    z, S = Kz.gen(), set()
    for e in (1, -1):
        S |= {1 + e * z, 1 + e * z ^ 2, 1 + e * z - z ^ 2, 1 + z ^ 2 + e * z ^ 3, 1 + e * (z + z ^ 3), 1 + e * z - z ^ 2 - e * z ^ 3}
        for e2 in (1, -1):
            S |= {1 - z ^ 2 + e * z ^ 3 + e2 * z ^ 4, 1 + e * z - z ^ 2 + e * z ^ 3 + e2 * z ^ 4}
    return S


def table_job(job):
    """For one rhobar: the type of the continued fraction, and the lifts modulo 9 of degree <= D with the law."""
    bar, sigma, D = job
    E = Expansion(Kz(list(bar)), sigma)
    if E.square:
        return bar, 'square', None, None, 0, []
    pre, per = [a.degree() for a in E.pre], [a.degree() for a in E.per]
    if E.maxd == 1:
        return bar, 'no gap', pre, per, 0, []
    if E.maxd >= 4:
        return bar, 'degree >= 4', pre, per, 0, []
    lifts = [(1,) + tuple(b + 3 * t for b, t in zip(bar[1:], ts)) for ts in itertools.product(range(3), repeat=D)]
    return bar, 'gaps', pre, per, len(lifts), [rho for rho in lifts if law(rho, E)]


def table(part, sigma, D, cond, cpus):
    """Compares the classes modulo 9 of degree <= D (with gaps, and all d_j <= 3 for j >= 2) which have the law with the condition cond."""
    t0 = time.time()
    jobs = [((1,) + c, sigma, D) for c in itertools.product(range(3), repeat=D) if any(c)]
    with multiprocessing.get_context('fork').Pool(cpus) as pool:
        rows = [r for r in pool.imap(table_job, jobs) if r[1] != 'square']
    print('Theorem 6.1(%s): f = %s, degree <= %d.  One line per rhobar: degrees of the partial quotients, number of lifts mod 9 with the law'
          % (part, {0: 'G', 1: '(G-1)/x', -1: 'xG'}[sigma], D))
    for bar, kind, pre, per, n, good in rows:
        print('  %s: %s (%s) %s' % (show(bar), show(pre), show(per), '%d of %d' % (len(good), n) if kind == 'gaps' else kind))
    count = {k: sum(1 for r in rows if r[1] == k) for k in ('no gap', 'degree >= 4', 'gaps')}
    good = set(rho for r in rows for rho in r[5])
    expected = set()
    for c in itertools.product(range(9), repeat=D):
        c = (1,) + c + (0,) * (5 - D)
        if cond is not None and cond(c, tuple(a % 3 for a in c)):
            expected.add(c[:D + 1])
    assert good == expected
    print('  %d classes rhobar: %d without gap after s_1, %d with a partial quotient a_j of degree >= 4 (j >= 2), %d others'
          % (len(rows), count['no gap'], count['degree >= 4'], count['gaps']))
    print('  among the %d lifts modulo 9 of the others, the law holds for exactly the %d classes of the theorem: OK' % (sum(r[4] for r in rows), len(good)),
          flush=True)
    sys.stderr.write('(%s) %d s\n' % (part, time.time() - t0))
    return rows, count


def run_tables(cpus):
    rows, count = table('i', 0, 4, None, cpus)
    assert count['degree >= 4'] == 0 and set(Kz(list(r[0])) for r in rows if r[1] == 'no gap') == twenty() and len(twenty()) == 20
    print('  the classes without gap are the twenty polynomials of the theorem: OK')
    rows, count = table('ii', 1, 3, cond_ii, cpus)
    assert count['degree >= 4'] == 0 and sorted(r[0] for r in rows if r[1] == 'no gap') == [(1, 1, 0, 0), (1, 2, 0, 0)]
    print('  the classes without gap are 1 + x and 1 - x: OK')
    rows, count = table('iii', -1, 4, cond_iii, cpus)
    assert count['degree >= 4'] == 0 and count['no gap'] == 0
    table('iv', 0, 5, cond_iv, cpus)
    print('Theorem 6.1 is certified')


if 'tables' in sys.argv[1:]:
    run_tables(int(dict(a.split('=') for a in sys.argv[1:] if '=' in a).get('cpus', 8)))
else:
    run_examples()
