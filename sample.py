"""Supplementary numerical tests. Requires NumPy. The paper proves the bound."""
import numpy as np
rng = np.random.default_rng(15871)
N = 10000
I = np.eye(4)
X = np.array([[0,1],[1,0]])
Y = np.array([[0,-1j],[1j,0]])
Z = np.diag([1,-1])
X1, X2 = np.kron(Z,Z), np.kron(np.eye(2),Z)
Z1, Z2 = np.kron(X,Z), np.kron(Y,Y)
R, S = X1@X2, Z1@Z2
T = R@S


def entropy(w):
    return -(w*np.log2(np.maximum(1e-300, w))).sum(axis=-1)


def h(x):
    return entropy(np.stack(((1+x)/2,(1-x)/2),axis=-1))


def g(x):
    return 1-h(x)


def f(x):
    return h(np.sqrt(np.clip(1-x*x,0,1)))


def measurement(M, rho):
    B = np.asarray(M, dtype=complex)
    if B.ndim == 3:
        B = B.transpose(2,0,1)/2
    P = B.conj().swapaxes(-1,-2) @ rho @ B
    return entropy(P.diagonal(axis1=-2,axis2=-1).real)


def test(rho, phases, label):
    def val(M):
        return np.einsum("nij,ji->n",rho,M).real
    def check(left,right):
        assert np.all(np.isfinite(left)) and np.min(left-right) > -2e-10
    a,b,c,d,e = phases
    o = np.ones_like(a)
    F = [[o,o,o,o],[o,o,-o,-o],[o,-o,a,-a],[o,-o,-a,a]]
    J = [[o,o,o,o],[b,-b,c,-c],[-o,-o,o,o],[b,-b,-c,c]]
    K = [[o,o,o,o],[d,-d,e,-e],[d,-d,-e,e],[-o,-o,o,o]]
    hi,hf,hj,hk = [measurement(M,rho) for M in (I,F,J,K)]
    x1,x2,z1,z2,r,y = map(val,(X1,X2,Z1,Z2,R,T))
    t,z = abs(r),abs(val(S))
    m = np.maximum(t,z)
    q,p = (1+t)/2,(1-t)/2
    sign = np.where(r>=0,1,-1)
    u = np.divide(x1-sign*x2,2*p,out=np.zeros_like(p),where=(p>1e-14))
    v = (x1+sign*x2)/(2*q)
    check(hf,1-g(y)+f(m))
    check(hj,1-g(z1)+f(x2))
    check(hk,1-g(z2)+f(x1))
    check(-abs(hi-(2-g(t)-p*g(u)-q*g(v))),0)
    check(1+g(z),g(z1)+g(z2)+g(t)+g(y))
    check(1-p*u*u/2,z)
    D0 = p*g(u)+q*g(v)-f(x1)-f(x2)
    up = u*u*np.maximum(0,p-19*p*p/8)
    check(up,D0)
    check(f(m)-g(z),up)
    total = hi+hf+hj+hk
    check(total,4+f(m)-g(z)-D0)
    check(total,4)
    if label=="equality":
        check(-abs(total-4),0)
    print(f"{label}: {len(total)} cases, minimum total = {total.min():.12f} bits")


for rank in (1,4):
    V = rng.normal(size=(N,4,rank))+1j*rng.normal(size=(N,4,rank))
    rho = V @ V.conj().transpose(0,2,1)
    rho /= np.trace(rho,axis1=-2,axis2=-1)[:,None,None]
    test(rho, np.exp(2j*np.pi*rng.random((5,N))),f"rank {rank}")
phases = np.ones((5,128),complex)
phases[0] = np.exp(2j*np.pi*rng.random(128))
psi = np.array([1.,1.,0.,0.])/np.sqrt(2)
test(np.broadcast_to(np.outer(psi,psi),(128,4,4)), phases,"equality")
test(np.stack([np.diag(row) for row in I]),phases[:,:4],"basis states")
print("All numerical tests passed.")
