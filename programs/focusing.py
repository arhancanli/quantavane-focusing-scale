# Checks of formulas on examples. Exact: fractions, sympy. Floating point: numpy. The labels are explained in README.md.
# A control is a wrong formula or a changed example that has to be rejected.
import sys, time
from fractions import Fraction as Fr
import numpy as np, sympy as sp
T0 = time.time(); bad = []
def check(name, ok, info=''):
    ok = bool(ok); print(('ok        ' if ok else 'NOT OK    ')+name+('  '+info if info else ''))
    if not ok: bad.append(name)
def control(name, rejected, info=''):
    rejected = bool(rejected); print(('rejected  ' if rejected else 'NOT OK    ')+'control '+name+('  '+info if info else ''))
    if not rejected: bad.append('control '+name)

print('F. Powers, exact: a length is k^i t^j')
mul = lambda *v: tuple(sum(c) for c in zip(*v)); pw = lambda v, q: (v[0]*q, v[1]*q)
K, th0 = (Fr(1), Fr(0)), (Fr(0), Fr(1))
def four(L):
    s2 = mul(th0, pw(L, 3)); b_ = mul(s2, pw(L, -1)); D = pw(th0, -1)
    return [mul(K, D, pw(L, -2), pw(s2, -1)), mul(s2, pw(L, -3)), mul(pw(b_, 2), D, pw(L, -4)), mul(L, pw(L, -2), pw(mul(K, pw(L, -2)), Fr(1, 3)))]
small = lambda v: 2*v[0]-v[1] == -1 and v[0] >= 0                           # v is t times a power v[0] >= 0 of k t^2
L5, L4 = (Fr(1, 5), Fr(-3, 5)), (Fr(1, 4), Fr(-1, 2))
check('F1', all(small(v) for v in four(L5))); control('F1', not all(small(v) for v in four(L4)))
two = lambda L: [mul(K, pw(th0, -1), pw(L, -4)), mul(pw(K, Fr(1, 2)), pw(L, -2))]
check('F2', all(small(v) for v in two(L4))); control('F2', not all(small(v) for v in two((Fr(1, 3), Fr(-1, 3)))))
gr = lambda al: 3-6*al                                                       # t ~ l^-3: t^-1 (k t^2)^al ~ l^gr(al)
check('F3', gr(Fr(1, 3)) == 1 and gr(Fr(7, 20)) < 1); control('F3', not gr(Fr(3, 10)) < 1)

sc = lambda al: (al, 2*al-1)                                                  # t^-1 (k t^2)^al
check('F4', [sc(Fr(*q)) for q in ((1, 5), (2, 9), (5, 22), (1, 4), (3, 10), (1, 3))] == [L5, (Fr(2, 9), Fr(-5, 9)), (Fr(5, 22), Fr(-6, 11)), L4, (Fr(3, 10), Fr(-2, 5)), (Fr(1, 3), Fr(-1, 3))])
ex = lambda al: (sc(al)[0]+sc(al)[1], -3*sc(al)[1])                           # t = k l^-3: the scale is k^i l^j, to be compared with l (l^2/k)^(1-3al)
check('F5', all(ex(al) == (3*al-1, 1+2*(1-3*al)) for al in (Fr(1, 5), Fr(2, 9), Fr(5, 22), Fr(1, 4), Fr(3, 10), Fr(1, 3))) and [1-3*Fr(*q) for q in ((1, 5), (2, 9), (5, 22), (1, 4), (3, 10), (1, 3))] == [Fr(2, 5), Fr(1, 3), Fr(7, 22), Fr(1, 4), Fr(1, 10), 0])
control('F5', not ex(Fr(1, 5)) == (3*Fr(1, 5)-1, 1+3*(1-3*Fr(1, 5))))
kap = 2.612e-70; val = [kap**al*3000**(1-2*al) for al in (1/5, 2/9, 5/22, 1/4, 3/10, 1/3)]
check('F6', all(abs(x/y-1) < .03 for x, y in zip(val, (1.5e-12, 2.9e-14, 1.2e-14, 2.2e-16, 3.3e-20, 9.2e-23))) and abs(kap/1e9/2.6e-79-1) < .01, ', '.join('%.2e' % x for x in val))
over = lambda j, al: -(al+j*(2*al-1))                                         # t = k^j in the unit L: the scale is L (L^2/k)^over
check('F7', [over(Fr(1, 2), Fr(*q)) for q in ((1, 5), (2, 9), (5, 22), (1, 4))] == [Fr(1, 10), Fr(1, 18), Fr(1, 22), 0] and [over(Fr(3, 4), Fr(*q)) for q in ((5, 22), (1, 4), (3, 10))] == [Fr(2, 11), Fr(1, 8), 0])
control('F7', not over(Fr(1, 2), Fr(3, 10)) >= 0)
print('G. z\' = z^2/2 + r')
check('G1', 1+2*Fr(15, 16)**2-Fr(1, 16) >= Fr(26, 10) and 4/(1-1/2.6) < 6.6, '%.3f, %.2f' % (1+2*(15/16)**2-1/16, 4/(1-1/2.6)))
def ricc(q, w=.4, h=1e-3):                                                   # r = -q (1/w) on [0, w) and -q after it
    z, s, low = 1., 0., 1.
    while s < 6.6 and z < 1e6:
        r = -q-(q/w if s < w else 0); z += h*(z*z/2+r) if z < 50 else z*z*h/2; low = min(low, z); s += h
        if z < 0: return low, None
    return low, s
lo, sf = ricc(1/80, .01); check('G2', lo > 15/16 and sf is not None and sf < 6.6, 'minimum %.4f, end %.2f' % (lo, sf))
lo, sf = ricc(.7); control('G2', sf is None or sf >= 6.6, 'minimum %.2f' % lo)

print('H. Two metrics 2 Om du dv - r^2 dS^2, exact')
u, v, R = sp.symbols('u v R', positive=True); s = u+v
Om = 2*sp.exp(-R)/R; ru, rv = -v*sp.exp(-R)/R, -u*sp.exp(-R)/R              # u v = (1 - R) e^R
Du = lambda f: sp.diff(f, u)+sp.diff(f, R)*ru; Dv = lambda f: sp.diff(f, v)+sp.diff(f, R)*rv
zero = lambda e: sp.simplify(e.subs(u, (1-R)*sp.exp(R)/v)) == 0; lO = sp.log(2)-R-sp.log(R)
check('H1', zero(Du(rv)-Dv(ru)) and zero(Du(rv)+(ru*rv+Om/2)/R) and zero(Du(Dv(lO))+2*Du(rv)/R) and zero(Dv(rv)-Dv(lO)*rv) and zero(Du(ru)-Du(lO)*ru))
control('H1', not zero(Du(rv)+(ru*rv-Om/2)/R))
at = lambda e: sp.simplify(e.subs(u, 0).subs(R, 1)); check('H2', at(rv) == 0 and at(Du(rv)+Om/2/R) == 0 and at(ru) == -v*sp.exp(-1))
O2 = 2/s**2; d = sp.diff; l2 = sp.log(O2); eq = lambda L: (sp.simplify(-O2/2-L*O2/2), sp.simplify(d(l2, u, v)+O2*L))
check('H3', eq(-1) == (0, 0)); control('H3', eq(1) != (0, 0))
fs = [1/s, (u-v)/s, u*v/s]
check('H4', all(sp.simplify(e) == 0 for f in fs for e in (d(f, u, v)-O2*f, d(f, u, 2)-d(l2, u)*d(f, u), d(f, v, 2)-d(l2, v)*d(f, v))))
check('H5', sp.simplify(sp.Matrix([[f, d(f, u), d(f, v)] for f in fs]).det()) != 0); control('H4', sp.simplify(d(1/s**2, u, v)-O2/s**2) != 0)

k, q = sp.symbols('k q', positive=True); W, a1, a2, e = sp.symbols('W a1 a2 e'); rr = 1+k*q     # r = 1 + k q, L = -1
lhs = (-(k*a1*k*a2+W/2)/rr+W*rr/2+4*sp.pi*rr*k*e)/k; rhs = lambda f: W*q*(1+f*k*q)/(1+k*q)-k*a1*a2/rr+4*sp.pi*rr*e
check('H6', sp.simplify(lhs-rhs(sp.Rational(1, 2))) == 0 and sp.simplify(sp.limit(rhs(sp.Rational(1, 2)), k, 0)-W*q-4*sp.pi*e) == 0); control('H6', sp.simplify(lhs-rhs(1)) != 0)

print('I. Along u = const: (r_v/Om)_v = -4 pi k (r/Om) E, floating point, in units of k')
def cone(th, l, sg=-1., n=2000, len_=.4):                                   # Om = 2/(u+v)^2, r = 1, start at u = v = -1; E = sg l^2 for v+1 <= .3/l
    x = np.linspace(0, len_, n+1); O = 2/(x-2)**2; E = sg*l*l*(x <= .3/l); f = -4*np.pi*E/O; w = -th/O[0]+np.concatenate([[0], np.cumsum((f[1:]+f[:-1])/2)*x[1]])
    return w, np.concatenate([[0], np.cumsum((O[1:]+O[:-1])/2)*x[1]])        # w and the affine parameter
w, lam = cone(.5*20, 20); i = np.argmax(w > 0); check('I1', w[0] < 0 < w[-1] and 0 < lam[i] < .02, '%.1f to %.1f, sign changes at %.4f' % (w[0], w[-1], lam[i]))
control('I1 other sign', not cone(.5*20, 20, 1.)[0][-1] > 0); control('I1 l^2 in the place of l at the start', not cone(.5*400, 20)[0][-1] > 0)
print('time %.1f s' % (time.time()-T0))
print('RESULT ALL CHECKS PASSED' if not bad else 'RESULT CHECKS FAILED: '+'; '.join(bad)); sys.exit(1 if bad else 0)
