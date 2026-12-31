"""Exact checks for the four-bit bound. Python 3, standard library only."""
from fractions import Fraction as Q
from itertools import product

if not __debug__:
    raise RuntimeError("Run without -O so that all checks are enabled.")


def scalar_checks():
    # Bound ln 2 by the artanh series at 1/3 and a geometric tail.
    low = 2 * (Q(1, 3) + Q(1, 81))
    high = low + Q(2, 5 * 3**5) / (1 - Q(1, 9))
    assert Q(69, 100) < low < high < Q(7, 10)
    assert 1 / (2 * low) < Q(29, 40) < Q(3, 4)
    for s, w, b, expected, target in [
        (Q(1, 16), Q(1, 64), Q(6), Q(71, 1024), Q(1, 16)),
        (Q(3, 16), Q(1, 21), Q(13, 3), Q(440907, 3512320), Q(1, 8))
    ]:
        assert 0 < w < Q(1, 2) and 4*w*(1-w) <= s
        assert (1/w)**b.denominator >= 2**b.numerator
        bound = w*(b + Q(10, 7)*(1-w)) - Q(29, 40)*s - Q(11, 40)*s**2
        assert bound == expected and bound > target
        print(f"L({s}) >= {bound} > {target}")
    # Subtract d(p) from the three quadratics in Lemma 3.
    for a, b, c in [(4, -4, 1), (2, -2, Q(17, 32)),
                    (-Q(1, 8), Q(1, 2), Q(1, 32))]:
        a, b = a + Q(19, 8), b - 1
        delta = b*b - 4*a*c
        assert a > 0 and delta < 0
        print(f"Discriminant = {delta}")
    assert 1/(4*Q(19, 8)) == Q(2, 19) < Q(1, 8)
    # The corner identities have degree <= 4. Five points suffice.
    for j in range(5):
        p = Q(j, 8)
        q, t = 1-p, 1-2*p
        def B(u, v):
            return (p*t*u - q*t*v -
                    (p*p*(1-p*p)*u + q*q*(1-q*q)*v - 6*p*p*q*q*u*v)/2)
        assert B(0, 0) == 0
        assert B(0, 1) == -q*t-q*q*(1-q*q)/2
        assert B(1, 0) == p-Q(19, 8)*p*p-p*p*(Q(1, 4)-p*p)/2
        assert B(1, 1) == -t*t-t*t*(1-t*t)/4
    print("All four polynomial corner identities verified.")


def mat(a, b):
    return tuple(tuple(sum(x*y for x,y in zip(row,col)) for col in zip(*b))
                 for row in a)


def col(a, v):
    return tuple(sum(x*y for x,y in zip(row,v)) for row in a)


def kron(a, b):
    return tuple(tuple(x*y for x in r for y in s) for r in a for s in b)


def sign(a, z):
    return tuple(tuple(z*x for x in r) for r in a)


def matrix_checks():
    # All entries and operations below are integers. YY is real.
    i, x, z = ((1,0),(0,1)), ((0,1),(1,0)), ((1,0),(0,-1))
    unit = kron(i, i)
    X1, X2 = kron(z, z), kron(i, z)
    Z1 = kron(x, z)
    Z2 = ((0,0,0,-1),(0,0,1,0),(0,1,0,0),(-1,0,0,0))
    R, S = mat(X1, X2), mat(Z1, Z2)
    T = mat(R, S)
    assert (R, S, T) == (kron(z, i), kron(z, x), kron(i, x))
    for op in (X1,X2,Z1,Z2,R,S,T):
        assert mat(op,op) == unit
    for A,B in [(X1,Z1),(X2,Z2),(Z1,R),(S,X1)]:
        assert mat(A,B) == sign(mat(B,A),-1)
    for A,B in [(X1,Z2),(X2,Z1),(Z1,Z2),(Z1,S),(R,S),(R,X1),(R,T)]:
        assert mat(A,B) == mat(B,A)
    # Every column is affine in a single phase, so the two signs
    # suffice for the linear eigenvector and interchange identities.
    for a,b,c,d,e in product([-1,1],repeat=5):
        F = [(1,1,1,1),(1,1,-1,-1),(1,-1,a,-a),(1,-1,-a,a)]
        J = [(1,b,-1,b),(1,-b,-1,-b),(1,c,1,-c),(1,-c,1,c)]
        K = [(1,d,d,-1),(1,-d,-d,-1),(1,e,-e,1),(1,-e,e,1)]
        for basis,A,D,sgn in [(F,T,R,1),(J,Z1,X2,-1),(K,Z2,X1,1)]:
            assert mat(A,D) == mat(D,A)
            for k,v in enumerate(basis):
                assert col(A,v) == tuple(sgn*(1 if k<2 else -1)*x for x in v)
                assert col(D,v) == basis[k^1]
            if b==c==d==e==1:
                assert sorted((v[0]+v[1])**2 for v in basis) == [0,0,4,4]
    print("Pauli identities, affine column relations and equality example verified.")


if __name__ == "__main__":
    matrix_checks()
    scalar_checks()
    print("All exact checks passed.")
