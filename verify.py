#!/usr/bin/env python3
"""Finite tests for Higher periods in outer symplectic billiards.

Only the Python standard library is needed.

The checks do not decide existence of an arbitrary smooth flat return.
"""
from fractions import Fraction as F
from math import comb
from itertools import product

DIMS = (4, 6, 8)
PERIODS = (4, 5, 6)


def check(ok, msg):
    if not ok:
        raise AssertionError(msg)


def eye(n):
    return [[F(i == j) for j in range(n)] for i in range(n)]


def trans(a):
    return [list(c) for c in zip(*a)]


def scale(c, a):
    return [[c*x for x in row] for row in a]


def add(a, b, s=1):
    return [[x + s*y for x, y in zip(r, t)] for r, t in zip(a, b)]


def dot(u, v):
    return sum(x*y for x, y in zip(u, v))


def mul(a, b):
    cols = trans(b)
    return [[dot(r, c) for c in cols] for r in a]


def mv(a, v):
    return [dot(r, v) for r in a]


def reduce_rows(a, width=None):
    """Rational reduced echelon form, optionally carrying extra columns."""
    b = [list(map(F, r)) for r in a]
    pivots = []
    for j in range(len(b[0]) if width is None else width):
        i = len(pivots)
        k = next((k for k in range(i, len(b)) if b[k][j]), None)
        if k is None:
            continue
        b[i], b[k] = b[k], b[i]
        t = b[i][j]
        b[i] = [v/t for v in b[i]]
        for k, row in enumerate(b):
            if k != i and row[j]:
                b[k] = [v-row[j]*w for v, w in zip(row, b[i])]
        pivots.append(j)
    return b, pivots


def inv(a):
    n = len(a)
    b, piv = reduce_rows([r + s for r, s in zip(a, eye(n))], n)
    check(len(piv) == n, "unexpected singular matrix")
    return [r[n:] for r in b]


def kernel(a):
    b, piv = reduce_rows(a)
    n = len(a[0])
    result = []
    for j in range(n):
        if j not in piv:
            v = eye(n)[j]
            for i, p in enumerate(piv):
                v[p] = -b[i][j]
            result.append(v)
    return result


def symp(d):
    # Omega(u,v) = u^t W v; J = -W
    return [[F((1 if i % 2 == 0 else -1) if j == (i ^ 1) else 0)
             for j in range(d)] for i in range(d)]


def marking(d, curvature_rank, seed):
    """Incoming/outgoing differentials at normal e_0, with a mixed shape matrix."""
    check(1 <= curvature_rank < d, "curvature rank")
    I, W = eye(d), symp(d)
    t = F(seed+2, seed+1)
    # S=U U^t, U has full column rank, S00>0 on the tangent hyperplane.
    u = [[F(0) if i < j else (F(1) if i == j else F((i+2*j+seed) % 5-2, 7))
          for j in range(curvature_rank)] for i in range(d-1)]
    S = mul(u, trans(u))
    H = [[F(0)]*d] + [[F(0)] + row for row in S]
    P = eye(d)
    P[0][0] = 0
    ne = scale(t, H)
    ne[0][0] = 1
    de = mul(scale(-1, W), ne)
    A, B = add(P, de, -1), add(P, de)
    Ai = inv(A)
    R = mul(B, Ai)
    Ri = inv(R)
    check(mul(mul(trans(R), W), R) == W, "symplectic step")
    Q = scale(F(1, 2), add(mul(W, R), trans(mul(W, R))))
    check(mul(mul(trans(A), Q), A) == scale(2*t, H), "step quadratic form")
    check(mv(R, I[1]) == [-x for x in I[1]], "negative ray multiplier")
    check(len(kernel(add(R, I, -1))) == d-1-curvature_rank, "deficient rank")
    check(len(kernel(add(R, I))) == 1, "contact submersion")
    E = scale(F(1, 2), add(R, I, -1))
    T = scale(F(1, 2), add(add(scale(2, I), R, -1), Ri, -1))
    check(scale(2, mul(mul(trans(E), W), E)) == mul(W, T), "two-form")
    if curvature_rank == d-1:
        check(sum(T[j][j] for j in range(2, d)) > 0, "quotient trace")
    # Vary the table by translation b at fixed input, for every b at once.
    # W_+=(R^-1-I)b, Z=-e, D_Z R = t*dR/dt in this chart.
    Dt = mul(scale(-1, W), H)
    ZR = scale(t, mul(mul(add(I, R), Dt), Ai))
    out = add(Ri, I, -1)
    bracket = add(mul(scale(-1, E), out), mul(mul(Ri, ZR), Ri))
    check(scale(F(-1, 2), mul(R, out)) == E, "incoming translation")
    check(add(bracket, scale(F(1, 2), mul(Ri, out))) == E, "outgoing translation")
    return R


def symbol_test(d, kinds):
    """Build the full first-order symbol in a class with common ray e_1."""
    k = len(kinds)
    I, W = eye(d), symp(d)
    rs = [marking(d, rank, j+1) for j, rank in enumerate(kinds)]
    ks = [kernel(add(R, I, -1)) for R in rs]
    # The moment curve in the ray orthogonal avoids finitely many hyperplanes.
    for t in range(1, 2+d*k):
        v = [0] + [t**j for j in range(d-1)]
        xi = mv(trans(W), v)
        if all(dot(xi, K[0]) != 0 for K in ks if K):
            break
    else:
        raise AssertionError("no test covector")
    check(xi[1] == 0, "covector on the quotient")
    rows = []
    def block(i, r):
        return [F(0)]*(i*d) + list(r) + [F(0)]*((k-i-1)*d)

    # For each unknown b_i, xi wedge i_(b_i) Omega = 0.
    for i, K in enumerate(ks):
        for a in range(d):
            for j in range(a):
                row = [xi[a]*W[h][j] - xi[j]*W[h][a] for h in range(d)]
                if any(row):
                    rows.append(block(i, row))
        if K:
            # Differentiate the image constraint in a kernel direction.
            u = K[0]
            rows.append(block(i, [dot(xi, u)*z for z in mv(W, u)]))
            check(all(dot(mv(W, u), col) == 0
                      for col in trans(add(rs[i], I, -1))), "image orthogonality")
    # R_i^-1 b_i + c^-1 R_j b_j modulo e_1. The offsets set c.
    for i in range(k-1):
        cinv = F(i+3, i+2)/F(i+4, i+3)
        left, right = inv(rs[i]), scale(cinv, rs[i+1])
        for j in range(d):
            if j != 1:
                rows.append([x+y for x, y in zip(block(i, left[j]), block(i+1, right[j]))])
    rows.extend([r*k for r in I])
    check(len(reduce_rows(rows)[1]) == k*d, "symbol injectivity")


def count_checks():
    for d, q in product((4, 6, 8, 12, 24), (4, 5, 6, 11, 37)):
        for k in (3*q+1, 3*q+7, 19*q):
            for r in (0, 3, 3*(q-1)):
                gap = comb(k+d-2, d-2) - comb(k-r+d-2, d-2)
                check(gap <= r*comb(k+d-3, d-3), "directional derivative kernel")
        N = 3*q+1
        for _ in range(128):
            B = d*d+d+q*d*comb(3*q+d, d)+q*d*(3*q+1)*comb(N+d-2, d-2)
            if comb(N+d-1, d-1) > 2*B+1:
                break
            N *= 2
        else:
            raise AssertionError("dimension comparison")
    # The lower bound for separation between different polygon planes
    # also separates caps of twice the unperturbed radii.
    for q in range(4, 101):
        for k in range(q+1, 103):
            lower = F(1, 2*q*(q+1))
            check(F(2, 100*q*q)+F(2, 100*k*k) < lower, "disjoint caps")
            gap = F(1, q)-F(1, k)
            check(gap**2 >= lower**2*(1+F(1, q*q))*(1+F(1, k*k)),
                  "separation of complex lines")
    # One interpolation test for the polarization argument in three variables.
    nodes = [p for p in product(range(4), repeat=3) if sum(p) <= 3]
    table = [[(1+i)**a*(1+j)**b*(1+k)**c for a, b, c in nodes]
             for i, j, k in nodes]
    check(len(reduce_rows(table)[1]) == comb(6, 3), "monomial span")


def four_area(d):
    # Compare the two forms on a full pair of coordinate bases by polarization.
    W = symp(d)
    def values(v):
        p = [v[j*d:(j+1)*d] for j in range(4)]
        diag = [[x-y for x, y in zip(p[j], p[j+2])] for j in (0, 1)]
        return (sum(dot(p[j-1], mv(W, p[j])) for j in range(4)),
                dot(diag[0], mv(W, diag[1])))
    for i in range(4*d):
        for j in range(i+1):
            v = [0]*(4*d)
            v[i] += 1
            v[j] += 1
            a, b = values(v)
            check(a == b, "four-step diagonal area")


def finite_type_example(d):
    """Test the singular inputs of |x|^2 + sum y_j^4 = 1 in split coordinates."""
    n = d//2
    # Stereographic projection gives nonaxial rational unit vectors.
    for seed in (1, 2, 5):
        a = [F(k+1, seed+n) for k in range(n-1)]
        b = dot(a, a)
        x = [(1-b)/(1+b)] + [2*u/(1+b) for u in a]
        t = F(seed, seed+1)
        check(dot(x, x) == 1 and all(x), "unit direction")
        # J(X_- - P) points outwards in the projection argument.
        delta = [F(0)]*n + [-t*u for u in x]
        outward = [-u for u in delta[n:]] + delta[:n]
        check(outward == [t*u for u in x]+[F(0)]*n, "incoming normal orientation")
        check(dot(x, x)+sum((t*u)**4 for u in x) > 1, "strict exterior")
        normals = [x+[F(0)]*n]
        frames = kernel([x])
        for v in frames:
            normals.append(v+[F(0)]*n)
        # Standard sign in split coordinates, dot(Ju, v).
        check(all(dot(u[:n], v[n:]) == dot(u[n:], v[:n])
                  for u in normals for v in normals), "isotropic Gauss cone")
        inputs = [v+[-t*w for w in v] for v in frames] + [[F(0)]*n + [-w for w in x]]
        check(len(reduce_rows(inputs)[1]) == n, "singular stratum dimension")
        # At (x,0) the curvature vanishes in all y directions.  Use P_x in
        # x-perp, arbitrary P_y and arbitrary dt for the full incoming map.
        cols = inputs + [[F(0)]*n + v for v in eye(n)]
        check(len(reduce_rows(cols)[1]) == d-1, "singular marking corank")
        # At (0,e_j) the unnormalized characteristic has x component -4e_j.
        for v in eye(n):
            ex = [-4*w**3 for w in v]
            check(2*dot(ex, ex) > 0, "regular quartic contact")


def periodic_example(d, q):
    """Exact calculations in Q[z]/Phi_(4q), z=exp(2*pi*i/(4q))."""
    check(d in DIMS and q in PERIODS, "example scope")
    # Coefficients below the monic term of degree eight, in ascending order.
    low = {4: (1,0,0,0,0,0,0,0), 5: (1,0,-1,0,1,0,-1,0),
           6: (1,0,0,0,-1,0,0,0)}[q]
    basis = [tuple(r) for r in eye(8)]
    zero, one, z = (F(0),)*8, basis[0], basis[1]

    def plus(a, b, s=1):
        return tuple(x+s*y for x, y in zip(a, b))

    def times(a, b):
        c = [F(0)]*15
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    if y:
                        c[i+j] += x*y
        for k in range(14, 7, -1):
            if c[k]:
                for j, h in enumerate(low):
                    if h:
                        c[k-8+j] -= h*c[k]
        return tuple(c[:8])

    powers = [one]
    for _ in range(4*q):
        powers.append(times(powers[-1], z))
    check(powers[-1] == one and len(set(powers[:-1])) == 4*q, "cyclotomic order")
    def power(a):
        return powers[a % (4*q)]

    def quotient(a, b):
        matrix = trans([times(b, v) for v in basis])
        x = tuple(mv(inv(matrix), a))
        check(times(x, b) == a, "field division")
        return x

    def conj(a):
        return tuple(sum(x*power(-i)[j] for i, x in enumerate(a)) for j in range(8))

    def norm2(a):
        return times(a, conj(a))

    def half(a):
        return tuple(t/2 for t in a)

    def level(v):
        s = zero
        for beta, x in zip(weights, v):
            s = plus(s, times(beta, norm2(x)))
        return s

    imag = power(q)
    check(times(imag, imag) == plus(zero, one, -1), "complex structure")
    modes = [1 if q == 4 else 1+j % 2 for j in range(d//2)]
    weights = []
    for k in modes:
        check(0 < 2*k < q, "positive tangent slope")
        w = power(4*k)
        beta = quotient(plus(w, one, -1), times(imag, plus(w, one)))
        check(beta == conj(beta) and beta != zero, "real nonzero shape coefficient")
        weights.append(beta)
    # The ellipsoid is sum beta_j |x_j|^2 <= level(first midpoint).
    traj = [tuple(power(4*k*r) for k in modes) for r in range(q+1)]
    check(traj[0] == traj[q] and len(set(traj[:q])) == q, "least period")
    mids = []
    for x, y in zip(traj, traj[1:]):
        p = tuple(half(plus(a, b)) for a, b in zip(x, y))
        e = tuple(half(plus(b, a, -1)) for a, b in zip(x, y))
        mids.append(p)
        for a, b, pp, ee, beta in zip(x, y, p, e, weights):
            check(times(imag, times(beta, pp)) == ee, "characteristic half-edge")
            check(plus(pp, ee, -1) == a and plus(pp, ee) == b, "two charts")
            check(norm2(a) == plus(norm2(pp), norm2(ee)), "exterior offset")
        check(level(x) == plus(level(p), level(e)), "quadratic level")
        check(level(e) != zero and level(p) != zero, "nonzero levels")
    check(len(set(mids)) == q and len(set(map(level, mids))) == 1, "one table")
    check(len(set(map(level, traj))) == 1, "one invariant level")
    # Orthogonality of the signed Fourier modes gives the real affine span.
    modes_pm = sorted({k % q for j in modes for k in (j, -j)})
    for k in [0] + modes_pm:
        for j in modes_pm:
            val = zero
            for r in range(q):
                val = plus(val, power(4*(k-j)*r))
            expected = tuple(q*x for x in one) if k == j else zero
            check(val == expected, "Fourier character sum")

    def affine_dimension(points):
        """Column rank of the augmented real coordinate matrix, minus one.

        We eliminate in the cyclotomic field without division. All entries
        are real in the chosen embedding, so nonzero minors test real rank.
        """
        rows = [[one] + list(point) for point in points]
        pivots = 0
        for j in range(len(rows[0])):
            pivot = next((i for i in range(pivots, len(rows))
                          if rows[i][j] != zero), None)
            if pivot is None:
                continue
            rows[pivot], rows[pivots] = rows[pivots], rows[pivot]
            base = rows[pivots]
            for i in range(pivots + 1, len(rows)):
                row = rows[i]
                if row[j] != zero:
                    rows[i] = [plus(times(base[j], a), times(row[j], b), -1)
                               for a, b in zip(row, base)]
            pivots += 1
        return pivots - 1

    def coordinates(z):
        return (half(plus(z, conj(z))),
                times(power(-q), half(plus(z, conj(z), -1))))

    unlifted = [[v for z0 in point for v in coordinates(z0)] for point in traj[:q]]
    check(affine_dimension(unlifted) == len(modes_pm), "ellipsoid affine rank")

    # Section 8 in a unitary basis with first complex line L_q.
    # The explicit lift is as in (22). Smooth convergence of the infinite
    # collection of caps is proved analytically.
    rank = min(d-2, q-3)
    cap = F(1, 100*q*q)
    eps = cap**(q+4)
    check(10**4*q*eps/cap**2 < F(1, 4), "curvature budget")
    radius = quotient(one, half(plus(power(2), power(-2))))
    plane = [times(radius, power(4*j)) for j in range(q)]
    lift = [[eps*int(j == i) for i in range(d-2)] for j in range(rank)]
    lift += [[F(0)]*(d-2) for _ in range(q-rank)]
    check(len(set(plane)) == q and len(plane[rank:]) >= 3, "plane anchors")
    check(len(reduce_rows(lift)[1]) == rank, "independent lifts")
    check(rank+2 == min(d, q-1), "maximum affine dimension")
    lifted = [list(coordinates(z0)) + [tuple(a*v for v in one) for a in row]
              for z0, row in zip(plane, lift)]
    check(affine_dimension(lifted) == min(d, q-1), "lifted affine rank")
    pm, nm = [], []
    for i in range(q):
        j = (i+1) % q
        p = half(plus(plane[i], plane[j]))
        e = half(plus(plane[j], plane[i], -1))
        check(p == power(4*i+2) and norm2(p) == one, "unit projected midpoint")
        check(times(power(-q), e) == times(weights[0], p), "projected normal")
        a = [(u+v)/2 for u, v in zip(lift[i], lift[j])]
        b = [(v-u)/2 for u, v in zip(lift[i], lift[j])]
        n = mv(symp(d-2), b)
        check(mv(scale(-1, symp(d-2)), n) == b, "transverse characteristic")
        check(dot(a, a)*4 < cap**2, "small cap displacement")
        pm.append(a)
        nm.append(n)
    # tan(pi/q) > 1/q and 1-cos(2*pi/q) >= 8/q^2.
    for i in range(q):
        check(F(1, q)+dot(nm[i], pm[i]) > 0, "positive radial normal")
        for j in range(q):
            if i != j:
                gap = dot(nm[i], [a-b for a, b in zip(pm[i], pm[j])])
                check(F(8, q**3)+gap > 0, "strict cross support")
    if q >= 5:
        # Section 9, a different table with resonant first derivative.
        cs = half(plus(power(4), power(-4)))
        sn = times(power(-q), half(plus(power(4), power(-4), -1)))
        kappa = quotient(plus(one, cs), plus(cs, cs))
        c = quotient(plus(one, one), times(weights[0], kappa))
        check(times(c, sn) == tuple(4*a for a in cs), "curvature tuning")
        # R_{-theta} [[-1, 0], [c, -1]]
        def neg(x):
            return plus(zero, x, -1)
        L = [[plus(times(sn, c), cs, -1), neg(sn)],
             [plus(sn, times(cs, c)), neg(cs)]]
        def pair_mul(A, B):
            return [[plus(times(A[i][0], B[0][j]), times(A[i][1], B[1][j]))
                     for j in range(2)] for i in range(2)]
        check(plus(L[0][0], L[1][1]) == plus(cs, cs), "resonant trace")
        ident = [[one, zero], [zero, one]]
        acc = ident
        for r in range(1, q+1):
            acc = pair_mul(acc, L)
            check((acc == ident) == (r == q), "linear return order")
        for weight in range(1, q+1):
            val = zero
            for r in range(q):
                val = plus(val, power(4*weight*r))
            check((val == zero) == (weight < q), "first angular resonance")
    return len(modes_pm), rank+2


def main():
    for d in DIMS:
        four_area(d)
        finite_type_example(d)
        for ranks in ([d-1], [d-1]*4, [1, 1, 1, 1], [d-1, 1, d-2, d-1, 2]):
            symbol_test(d, ranks)
    print("PASS  rational marking, first variations, deficient and strong symbols, four-step area")
    print("PASS  singular marking and isotropic normal examples on finite-type bodies")
    count_checks()
    print("PASS  finite dimension inequalities, cap separations and monomial span")
    for d, q in product(DIMS, PERIODS):
        span, lifted = periodic_example(d, q)
        print("PASS  exact primitive q=%d in R^%d, ellipsoid span %d, lifted polygon span %d"
              % (q, d, span, lifted))
    print("PASS  resonant linear examples and angular sums for q=5,6")
    print("PASS  all finite checks. The general proofs are in the paper.")


if __name__ == "__main__":
    main()
