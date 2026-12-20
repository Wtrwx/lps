"""Exact audits for quintic.md. Python standard library only, no numerical tolerances."""
from fractions import Fraction as R

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


class Polynomial:
    """Sparse polynomials over Q. Keys are sorted tuples of variable names."""
    def __init__(self, x):
        if isinstance(x, dict):
            self.terms = {t: a for t, a in x.items() if a}
        elif isinstance(x, str):
            self.terms = {(x,): R(1)}
        else:
            self.terms = {(): R(x)} if x else {}

    def __add__(self, other):
        result = self.terms.copy()
        for t, a in poly(other).terms.items():
            result[t] = result.get(t, 0) + a
        return Polynomial(result)

    __radd__ = __add__

    def __neg__(self):
        return Polynomial({t: -a for t, a in self.terms.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        result = {}
        other = poly(other)
        for t, a in self.terms.items():
            for u, b in other.terms.items():
                key = tuple(sorted(t+u))
                result[key] = result.get(key, 0) + a*b
        return Polynomial(result)

    __rmul__ = __mul__

    def __pow__(self, n):
        assert isinstance(n, int) and n >= 0
        result = Polynomial(1)
        for _ in range(n):
            result *= self
        return result

    def __truediv__(self, d):
        return self * (R(1)/d)

    def __eq__(self, other):
        return self.terms == poly(other).terms

    def truncate(self, n):
        return Polynomial({t: a for t, a in self.terms.items() if len(t) <= n})

    def coeff(self, name, k):
        return self.terms.get((name,) * k, R(0))


def poly(x):
    return x if isinstance(x, Polynomial) else Polynomial(x)


def variables(names):
    return map(Polynomial, names.split())


def correction(X, E):
    return (16*X**2 + 809*X + 209 + 80*X*E + 460*E + 100*E**2)/1000


def equations(S, m, X, E, Q):
    return (E*S**2 - m*(12*X+219+30*E)*S/100 + correction(X, E),
            (S+5*m/2)**2 - Q*(2*m*S+4*X/5+R(3,5)+2*E-Q))


def identities():
    S, u, v = variables('S u v')
    W, Z, Q = u**2-v**2, u**2+v**2, (u-v)**2
    m = 2*(W-S)/5
    X = m**2
    E = Z-m*S-R(3,10)-2*X/5
    first, second = equations(S, m, X, E, Q)
    delta = sum((S-1+i*u)**5-(S+1+i*v)**5 for i in (1,-1))
    assert delta == -50*first and second == 0
    assert delta == 20*((S**3+3*S+S*Z/2)*W-S**4-2*S**2-R(1,5)
                        -(3*S**2+1)*Z-(Z**2+W**2)/4)
    # (7) cleared of denominators. Substitute h=wL=m/S, x=1/X, y=E/X.
    S, m, E, Q = variables('S m E Q')
    X = m**2
    first, second = equations(S, m, X, E, Q)
    assert X*first == E*X*S**2 - (R('.12')*X+R('2.19')+R('.3')*E)*m*S*X + (
        R('.016')*X**2+R('.809')*X+R('.209')+R('.08')*E*X+R('.46')*E+R('.1')*E**2)*m**2
    assert X*second == X*(S+5*m/2)**2 - 2*Q*m*S*X - (
        2*Q*m**2*(R('.4')*X+R('.3')+E)) + Q**2*m**2
    J = 2*Q-5
    K = Q*(4*X/5+R(3,5)+2*E-Q)-25*X/4
    A = E*J-(12*X+219+30*E)/100
    C = E*K+correction(X,E)
    z = m*S
    assert second == S**2-J*z-K
    assert first-E*second == A*z+C
    D = C**2+A*C*X*J-A**2*X*K
    assert D == (C+A*z)*(C-A*z+A*X*J) + A**2*X*second
    # Q=4. Recover u,v, then test the equality, separation and trace formulas.
    u, v = (S+5*m/2)/4+1, (S+5*m/2)/4-1
    assert (S-1+u) == (S+1+v)
    assert (S+1-v)/2 - (S-1-u)/2 == 2
    assert (S-1-u)/2 + (S+1-v)/2 == 3*S/4-5*m/8
    assert 3*(3*m)/4-2*(5*m)/8 == m
    # (9). Write h=H/T, F=N/D and ell=U/V.
    b = Polynomial('b')
    H, T, U, V = 2*b*(5+b), 5*(1+b), 4*b, (1+b)**2
    D = (5+b)**2
    N = 10*(1+b)-2*D/5
    assert 2*b*T**2*D == H*T*D + (2*D/5+N)*H**2
    assert (T+5*H/2)**2 * U*V == 4*b*T**2*(U+V)**2
    assert N*D*T**2 == ((R('.12')*D+R('.3')*N)*D*H*T
                        -(R('.016')*D**2+R('.08')*N*D+R('.1')*N**2)*H**2)
    print("Identities (3), (4), (5), (7), (9), (13) and Q=4 specialization passed.")


def pade(n):
    # Formal iteration modulo w^(2n+3). All dependences on the previous
    # iterate carry at least one extra power of w.
    order = 2*n+2
    w, q = variables('w q')
    f, L = Polynomial(0), Polynomial(R(1,2))
    for _ in range(order+1):
        h = (w*L).truncate(order)
        f, L = (((R('.12')+R('.3')*f)*h
                 -(R('.016')+R('.08')*f+R('.1')*f**2)*h**2).truncate(order),
                ((1+5*h/2)**2/2-w*L**2*(R('.4')+f)).truncate(order))
    mu = [f.coeff('w', i+1) for i in range(2*n+1)]
    assert f.coeff('w',0) == 0 and mu[0] == R(3,50)
    def integral(p):
        return sum(c * mu[len(t)] for t,c in p.terms.items())
    P, B, norms = [], [], []
    for j in range(n+1):
        p = q**j
        for prev, norm in zip(P, norms):
            p -= prev*(integral(prev*p)/norm)
        assert all(integral(p*q**k) == 0 for k in range(j))
        norm = integral(p*p)
        assert norm == integral(p*q**j) > 0
        b = sum((p.coeff('q',i) * mu[t] * q**(i-1-t)
                 for i in range(1,j+1) for t in range(i)), Polynomial(0))
        if j:
            assert p*B[-1]-P[-1]*b == -norms[-1]
        P.append(p)
        B.append(b)
        norms.append(norm)
    print(f"Positive norms and exact consecutive determinants passed through degree {n}.")


if __name__ == "__main__":
    identities()
    pade(12)
