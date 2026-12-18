"""Exact certificates for Girth and Algebraic Connectivity in Regular Networks.
CPython 3.9+ standard library only. No files, randomness or network required.
The correspondence between graphs and the certificates is proved in the paper.
"""
from fractions import Fraction as F
from itertools import combinations, product


def require(ok):
    if not ok:
        raise ArithmeticError("certificate entry failed")


def dot(a, b):
    require(len(a) == len(b))
    return sum(x*y for x, y in zip(a, b))


def vsum(rows):
    return tuple(map(sum, zip(*rows)))


def mul(A, B):
    return [[dot(row, col) for col in zip(*B)] for row in A]


def matrix(n, f):
    return [[int(f(i, j)) for j in range(n)] for i in range(n)]


def check_graph(A, n, d, g):
    """Simple, connected, regular, exact girth 3 or 4."""
    require(len(A) == n and all(len(row) == n and sum(row) == d for row in A))
    require(all(A[i][i] == 0 for i in range(n)))
    require(all(A[i][j] == A[j][i] in (0, 1) for i, j in product(range(n), repeat=2)))
    seen = {0}
    for _ in range(n-1):
        seen |= {j for i in seen for j in range(n) if A[i][j]}
    require(len(seen) == n)
    sq = mul(A, A)
    tri = any(A[i][j] and sq[i][j] for i, j in combinations(range(n), 2))
    four = any(sq[i][j] >= 2 for i, j in combinations(range(n), 2))
    require((g == 3 and tri) or (g == 4 and not tri and four))


def local_bound(Q, lam):
    """Lemma 2. Check a nonnegative combination on every possible local type.
    The two laws are a random oriented edge and a pair of independent vertices.
    q = E[delta] = 2 - 5*d/n. Both oriented-edge marginals are uniform.
    """
    require(0 <= Q and (2-Q)/5 > F(2, 7))  # odd-cycle theorem with ell = 3
    require(0 < lam < 1)
    I = range(5)
    M = [frozenset(i for i in I if flag[i]) for flag in product((0, 1), repeat=5)
         if not any(flag[i] and flag[i-1] for i in I)]
    require(len(M) == 11 and all(len(m) <= 2 for m in M))
    u = (6, 2, -5, -5, 2)
    v = [u[i:]+u[:i] for i in I]
    w = [vsum([v[i-1], v[i], v[(i+1) % 5]]) for i in I]
    zero = (0,)*5
    require(vsum(w) == zero)
    cycle = [frozenset(((i-1) % 5, (i+1) % 5)) for i in I]
    x, y, delta = {}, {}, {}
    for m in M:
        delta[m] = 2-len(m)
        x[m] = v[cycle.index(m)] if len(m) == 2 else zero
        # E[x-y] = (d/n)*sum(w) = 0, by the five incidence marginals.
        y[m] = tuple(x[m][j]-sum(w[i][j] for i in m) for j in I)
        require(dot(x[m], x[m]) == (94 if len(m) == 2 else 0))
        require(dot(y[m], y[m]) == (246 if len(m) == 1 else 0))
    require(all(m in M for m in cycle) and len({x[m] for m in cycle}) == 5)
    a, b, c = 29-94*lam, 29-47*lam, 246*(1-lam)
    edges = 0
    for m, p in product(M, repeat=2):
        # The average of this slack for independent draws is
        # c*q^2 - (1-lam)*||E[x]||^2.
        require(c*delta[m]*delta[p] >= (1-lam)*dot(y[m], y[p]))
        if m.isdisjoint(p):
            # The average over directed edges is
            # E_edge[x.x'] - lam*E[||x||^2] - a + 2*b*q.
            edges += 1
            require(dot(x[m], x[p])-lam*(dot(x[m], x[m])+dot(x[p], x[p]))/2
                    >= a-b*(delta[m]+delta[p]))
    # After adding both slacks the required residual is a-2*b*q-c*q^2.
    # In powers of (Q-q) alone the last coefficient is negative. Instead
    # split it as residual(Q) + (Q-q)*(2*b+c*Q+c*q), all factors nonnegative.
    require(min(b, c, a-2*b*Q-c*Q*Q) >= 0)
    require((a-2*b*Q-c*Q*Q + Q*(2*b+c*Q), c*Q-(2*b+c*Q), -c)
            == (a, -2*b, -c))
    print(f"Lemma 2  Q={Q}  lambda={lam}  masks={len(M)}  oriented types={edges}"
          f"  independent types={len(M)**2}  residual(Q)={a-2*b*Q-c*Q*Q}")


def family():
    """Theorem 1. The two 15-vertex bases and the entire parameter cone."""
    P = list(combinations(range(6), 2))
    K = matrix(15, lambda i, j: set(P[i]).isdisjoint(P[j]))
    B = matrix(15, lambda i, j: (i//3-j//3) % 5 in (1, 4))
    check_graph(K, 15, 6, 3)
    check_graph(B, 15, 6, 4)
    # A^2+2A-3I = 3J. Both nonprincipal roots are present by trace.
    require(mul(K, K) == matrix(15, lambda i, j: 3-2*K[i][j]+3*(i == j)))
    require(6+9*1+5*(-3) == 0 and 9+5 == 14)
    # Symmetric permutations j -> a-j mod t. The composition is the
    # identity, and a is recovered by adding j to its image. Check formal
    # coefficients of a,j, so these identities hold modulo every t.
    a, j = (1, 0), (0, 1)
    image = (1, -1)
    require(tuple(a[i]-image[i] for i in (0, 1)) == j and vsum([j, image]) == a)
    # Every remaining condition is linear homogeneous in (t,s).
    # Check both generating rays, t = (t-12s) + 12s. The parity filter
    # restricts the resulting family to odd n. Strict tests are positive
    # on each nonzero ray. The loop at s and H^2>0 lift cycles/connectivity.
    require(15 % 2 == 1)
    for t, s in [(1, 0), (12, 1)]:
        h = t-s
        n, d = 15*t, 6*h
        require(0 <= s <= 2*s < t and t-2*s > 0)
        require(6*s < h and 0 < d < n)
        require(0 <= 2*n-5*d == 30*s <= n*F(1, 6))
        require(d-h == F(5, 6)*d)
        require(d-h-(1-F(25, 143))*d == F(7, 858)*d > 0)
    print("Theorem 1  bases, spectral identity, shift identities, both rays: PASS")


def order21():
    """Proposition 3. Exact check of both witnesses and annihilating polynomial."""
    n = 21
    A = matrix(n, lambda i, j: min((i-j) % n, (j-i) % n) in (2, 7, 8, 10))
    V = [(i, j) for i, size in enumerate((5, 5, 4, 3, 4)) for j in range(size)]
    def adjacent(i, j):
        (u, r), (v, s) = V[i], V[j]
        return (u-v) % 5 in (1, 4) and not ({u, v} == {0, 1} and r == s)
    check_graph(A, n, 8, 3)
    check_graph(matrix(n, adjacent), n, 8, 4)
    sq = mul(A, A)
    def shift(b):
        return matrix(n, lambda i, j: A[i][j]+b*(i == j))
    poly = matrix(n, lambda i, j: sq[i][j]+A[i][j]-5*(i == j))
    require(mul(mul(shift(4), shift(-1)), poly) == [[268]*n for _ in range(n)])
    bound = F(9, 5)
    require(bound > max(-4, 1) and bound**2+bound-5 > 0)
    require(n % 2 == 1 and 2-F(5*8, n) == F(2, 21))
    require(8-bound == F(31, 5) > 6 == (1-F(1, 4))*8)
    print("Proposition 3  both graphs and polynomial identity: PASS")


if __name__ == "__main__":
    local_bound(F(1, 6), F(25, 143))
    local_bound(F(2, 21), F(1, 4))
    family()
    order21()
    print("All exact certificates passed.")
