# Exact tests for the paper "Best constants for products of normalized remainders of the exponential function".
# Python 3.8 or later, no other packages, fractions only, no rounding. Run: python3 verify.py
# S_{m,n}(u) is the sum of u^j / (j! binom(j+m+n, n)) over j >= 0.
from fractions import Fraction as Fr
from math import comb, factorial

# ---- polynomials in one variable: lists of Fractions, lowest degree first
def padd(p, q):
    n = max(len(p), len(q)); r = [Fr(0)]*n
    for i, c in enumerate(p): r[i] += c
    for i, c in enumerate(q): r[i] += c
    return r
def pscale(p, c): return [c*a for a in p]
def pmul(p, q):
    r = [Fr(0)]*(len(p)+len(q)-1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q): r[i+j] += a*b
    return r
def ppow(p, k):
    r = [Fr(1)]
    for _ in range(k): r = pmul(r, p)
    return r
def peval(p, t):
    v = Fr(0)
    for c in reversed(p): v = v*t + c
    return v
def pint(p, lo, hi):
    return sum(c*(hi**(i+1) - lo**(i+1))/(i+1) for i, c in enumerate(p))
def interpolate(xs, ys):
    res = [Fr(0)]
    for i, xi in enumerate(xs):
        num = [Fr(1)]; den = Fr(1)
        for j, xj in enumerate(xs):
            if j != i:
                num = pmul(num, [-xj, Fr(1)]); den *= (xi - xj)
        res = padd(res, pscale(num, ys[i]/den))
    return res

def psi_at(a, b, m, e):
    """value at the rational point e in (0,2) of the density of S_{m,a} S_{m,b}:
    S_{m,a}(u) S_{m,b}(u) = int_0^2 exp(u(2-e)) psi(e) de.
    In the paper psi = a! b! phi_{a,b}."""
    if b == 0:
        return a * e**(a-1) * (1-e)**m if e <= 1 else Fr(0)
    # integrand in x: a b x^(a-1) (e-x)^(b-1) ((1-x)(1-e+x))^m on [max(0,e-1), min(1,e)]
    p = [Fr(0)]*(a-1) + [Fr(a*b)]
    p = pmul(p, ppow([e, Fr(-1)], b-1))
    p = pmul(p, ppow(pmul([Fr(1), Fr(-1)], [1-e, Fr(1)]), m))
    return pint(p, max(Fr(0), e-1), min(Fr(1), e))

cache = {}
def PSI(a, b, m):
    """the two polynomials (on [0,1] and on [1,2]) by exact interpolation"""
    if (a, b, m) not in cache:
        d = a + b + 2*m + 2
        x1 = [Fr(i, d+1) for i in range(1, d+1)]
        x2 = [1 + Fr(i, d+1) for i in range(1, d+1)]
        cache[(a, b, m)] = (interpolate(x1, [psi_at(a, b, m, t) for t in x1]),
                            interpolate(x2, [psi_at(a, b, m, t) for t in x2]))
    return cache[(a, b, m)]

def S_coeff(m, n, j):      # j! times the j-th Maclaurin coefficient of S_{m,n}
    return Fr(1, comb(j+m+n, n))
def prod_coeff(m, a, b, j):
    return sum(comb(j, i) * S_coeff(m, a, i) * S_coeff(m, b, j-i) for i in range(j+1))

failures = 0
def report(name, count, bad):
    global failures
    failures += bad
    print("%s: %d cases, %d failures" % (name, count, bad))

def pairs(smax):
    """all s1 > t1 >= t2 > s2 >= 0 with s1 + s2 = t1 + t2 and s1 <= smax"""
    for s1 in range(2, smax+1):
        for s2 in range(0, s1-1):
            for k in range(1, (s1-s2)//2 + 1):
                yield (s1, s2), (s1-k, s2+k)
def constants(s, t):
    return (Fr(factorial(t[0])*factorial(t[1]), factorial(s[0])*factorial(s[1])),
            Fr(s[0]*s[1], t[0]*t[1]))

# Test 1: the product S_{m,a} S_{m,b} has the density psi. Both sides have the same Maclaurin coefficients.
bad = cnt = 0
for m in range(0, 4):
    for a in range(1, 6):
        for b in range(0, a+1):
            lo, hi = PSI(a, b, m)
            for t in (Fr(1, 7), Fr(5, 9)):      # the interpolation is right at other points too
                if peval(lo, t) != psi_at(a, b, m, t) or peval(hi, 1+t) != psi_at(a, b, m, 1+t):
                    bad += 1
            for j in range(0, 7):
                w = ppow([Fr(2), Fr(-1)], j)
                cnt += 1
                if pint(pmul(w, lo), Fr(0), Fr(1)) + pint(pmul(w, hi), Fr(1), Fr(2)) != prod_coeff(m, a, b, j):
                    bad += 1
report("test 1, density of the product", cnt, bad)

# Test 2: A* psi_s <= psi_t and B* psi_t <= psi_s at the 399 points i/200 of (0,2).
bad = cnt = 0
grid = [Fr(i, 200) for i in range(1, 400)]
for m in range(0, 5):
    for s, t in pairs(9):
        A, B = constants(s, t)
        cnt += 1
        for e in grid:
            vs = psi_at(s[0], s[1], m, e); vt = psi_at(t[0], t[1], m, e)
            if vt < A*vs or vs < B*vt:
                bad += 1
report("test 2, the two inequalities between densities", cnt, bad)

# Test 3: Maclaurin coefficients of J. None of the first 150 is negative for A = A*, one is negative for A = 1.01 A*.
def Jc(m, s, t, A, j):
    return prod_coeff(m, t[0], t[1], j) - A * prod_coeff(m, s[0], s[1], j)
bad = cnt = 0
for (m, s, t) in [(1, (3, 1), (2, 2)), (1, (2, 0), (1, 1)), (0, (4, 1), (3, 2)), (2, (5, 1), (3, 3))]:
    A = constants(s, t)[0]
    cnt += 1
    if min(Jc(m, s, t, A, j) for j in range(0, 150)) < 0: bad += 1
    first = next((j for j in range(0, 900) if Jc(m, s, t, A*Fr(101, 100), j) < 0), None)
    if first is None: bad += 1
    print("   m, s, t =", m, s, t, " A* =", A, " first negative coefficient with 1.01 A*: number", first)
report("test 3, coefficients of J", cnt, bad)

# Test 4: K at -40 and -120, partial sums with 700 terms. Positive for B = B*, negative for B = 1.01 B*.
def S(m, n, u, N=700):
    tot = Fr(0); term = Fr(1)
    for j in range(N):
        tot += term / comb(j+m+n, n)
        term = term * u / (j+1)
    return tot
bad = cnt = 0
for (m, s, t) in [(1, (3, 1), (2, 2)), (0, (4, 1), (3, 2)), (2, (5, 2), (4, 3))]:
    B = constants(s, t)[1]
    for u in (Fr(-40), Fr(-120)):
        ps = S(m, s[0], u)*S(m, s[1], u); pt = S(m, t[0], u)*S(m, t[1], u)
        cnt += 1
        if not (ps - B*pt > 0 > ps - Fr(101, 100)*B*pt): bad += 1
report("test 4, K far to the left", cnt, bad)

print("CONFIRMED" if failures == 0 else "FAILED")
