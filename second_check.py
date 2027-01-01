# Second test for the paper "Best constants for products of normalized remainders of the exponential function".
# It shares no code with verify.py. Python 3.8 or later, no other packages. Run: python3 second_check.py
#
# It uses only the power series of S_{m,n}, the rule S_{m,n}' = S_{m+1,n} and the product rule, and calculates with
# 400 digits. It looks at the derivatives of order 0 to 8 of G, H, J (with A = A*) and K (with B = B*) at six points,
# and at the signs of J far to the right and of K far to the left when the constant is a little too large.
from decimal import Decimal as D, getcontext
from functools import lru_cache
from math import comb, factorial

getcontext().prec = 400
TINY = D(10)**-200          # far above the rounding errors and far below all values that occur
ORDERS = range(9)
POINTS = (-80, -8, -1, 0, 1, 8)

@lru_cache(maxsize=None)
def S(m, n, u):
    total, term, j = D(0), D(1), 0
    while j <= 2*abs(u) + 10 or abs(term) > D(10)**-390:
        total += term / comb(j + m + n, n)
        j += 1
        term = term * u / j
        if term == 0:
            break
    return total

def product(m1, n1, m2, n2, order, u):
    """derivative of the given order of S_{m1,n1} S_{m2,n2} at u"""
    return sum(comb(order, i) * S(m1+i, n1, u) * S(m2+order-i, n2, u) for i in range(order+1))

def pairs(smax):
    return [((a, b), (a-k, b+k)) for a in range(2, smax+1) for b in range(a-1) for k in range(1, (a-b)//2 + 1)]

failures = 0
def report(name, values):
    global failures
    bad = sum(1 for v in values if not v)
    failures += bad
    print("%s: %d values, %d failures" % (name, len(values), bad))

report("G, derivatives positive", [
    product(m, n+l, m+k, n, r, u) - product(m, n, m+k, n+l, r, u) > TINY
    for m in range(3) for n in range(3) for k in (1, 2, 3) for l in (1, 2, 3) for r in ORDERS for u in POINTS])

report("H, derivatives positive", [
    product(s[0], n+1, s[1], n+1, r, u) - product(t[0], n+1, t[1], n+1, r, u) > TINY
    for n in range(3) for s, t in pairs(6) for r in ORDERS for u in POINTS])

right_J, right_K, wrong_J, wrong_K = [], [], [], []
for m in range(4):
    for s, t in pairs(7):
        A = D(factorial(t[0])*factorial(t[1])) / (factorial(s[0])*factorial(s[1]))
        B = D(s[0]*s[1]) / (t[0]*t[1])
        for u in POINTS:
            for r in ORDERS:
                ps = product(m, s[0], m, s[1], r, u)
                pt = product(m, t[0], m, t[1], r, u)
                right_J.append(pt - A*ps > TINY)
                right_K.append(ps - B*pt > TINY)
        ps, pt = S(m, s[0], 300)*S(m, s[1], 300), S(m, t[0], 300)*S(m, t[1], 300)
        wrong_J.append(pt - A*ps > TINY and pt - D("1.01")*A*ps < -TINY)
        ps, pt = S(m, s[0], -300)*S(m, s[1], -300), S(m, t[0], -300)*S(m, t[1], -300)
        larger = D("1.01")*B if B > 0 else D("0.01")
        wrong_K.append(ps - B*pt > TINY and ps - larger*pt < -TINY)
report("J with A = A*, derivatives positive", right_J)
report("K with B = B*, derivatives positive", right_K)
report("J at 300, positive for A*, negative for 1.01 A*", wrong_J)
report("K at -300, positive for B*, negative for 1.01 B* (or for 0.01 if B* = 0)", wrong_K)
print("CONFIRMED" if failures == 0 else "FAILED")
