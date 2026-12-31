"""Direct tests of the statement, independent of the Pauli reduction.

Take all nonzero four-vectors with entries 0, 1, -1, i, -i, up to global
phase. Test all five-tuples of fourth roots of unity. Squared overlap
numerators are exact small integers. Even the entropy comparison is exact.
"""
from itertools import product
from math import prod
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Run without -O so that all checks are enabled.")


@lru_cache(None)
def power(n):
    return n**n  # The zero entry contributes 0**0 = 1.


def multiplier(columns, v, denom):
    scores = []
    for col in columns:
        z = sum(x.conjugate()*y for x, y in zip(col, v))
        # Integer coordinates of magnitude <= 4 are exact in binary64.
        scores.append(int(z.real)**2+int(z.imag)**2)
    assert sum(scores) == denom
    return prod(map(power, scores))


def main():
    roots = (1, -1, 1j, -1j)
    tested = saturated = 0
    for v in product((0,)+roots, repeat=4):
        if next((x for x in v if x),0) != 1:
            continue
        n = sum(x != 0 for x in v)
        denom = 4*n
        # The I distribution has n scores equal to 4, with denominator 4n.
        base = power(4)**n
        F = [multiplier(((1,1,1,1),(1,1,-1,-1),(1,-1,a,-a),
                         (1,-1,-a,a)),v,denom) for a in roots]
        J = [multiplier(((1,b,-1,b),(1,-b,-1,-b),(1,c,1,-c),
                         (1,-c,1,c)),v,denom) for b,c in product(roots,repeat=2)]
        K = [multiplier(((1,d,d,-1),(1,-d,-d,-1),(1,e,-e,1),
                         (1,-e,e,1)),v,denom) for d,e in product(roots,repeat=2)]
        # For scores s, sum H = 4 log2(denom) - log2(prod s**s)/denom.
        bound = (denom//2)**(4*denom)
        for f,j,k in product(F,J,K):
            value = base*f*j*k
            assert value <= bound
            saturated += (value == bound)
            tested += 1
    assert tested == 156*4**5
    print(f"Cases = {tested}, exact equalities = {saturated}, violations = 0")


if __name__ == "__main__":
    main()
