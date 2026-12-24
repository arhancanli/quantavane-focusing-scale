# Floating point tests, on three metrics, of the energy inequality in long windows (Section 10 of the paper). No proof rests on them.
# Natural coordinates: ghat = 2 dU dv - dX^2 + q, window v = a s, U = s/a, |s| < 1/4, and q = O(delta/a^2) with all derivatives.
import numpy as np
bad = 0
def say(name, ok, text=""):
    global bad
    bad += not ok
    print(("ok      " if ok else "FAILED  ") + name + ("   " + text if text else ""))

# ---- Part 1. Exact plane wave q = h(v)|X|^2 dv^2 with h = delta a^-2 (0.4 + cos(v + 0.7)), delta = 3: R_vv = 2h changes its sign on the length 1.
# (A) mode sum: -(1/8 pi^3) int_0^oo w dw int_0^oo dm |int chi(s) e^{-iws} d/ds[ e(v)^-1 exp(-i m tau(v)/a) ] ds|^2, e'' = -h e, tau' = e^-2.
# (B) local formula: -||chi''||^2/(96 pi^2) + (1/8 pi^2) int chi^2 a^4 (h''/60 - 7h^2/60) ds (the tail V is zero in a plane wave).
chi = lambda s: np.where(abs(s) < .25, (1 - 16*np.minimum(s*s, 1/16))**6, 0.)
n = 2048; s = (np.arange(n) - n/2)/n; ds = 1/n; ch = chi(s)
d2 = np.fft.ifft(-(2*np.pi*np.fft.fftfreq(n, ds))**2*np.fft.fft(ch)).real
flat = -np.sum(d2**2)*ds/(96*np.pi**2)
def shape(v): return .4 + np.cos(v + .7), -np.cos(v + .7)             # f and f''
def modes(a, amp, e0, e1):
    v0 = -.25*a; N = 8000; dv = .5*a/N; y = np.array([e0, e1, 0.]); out = [y]
    F = lambda v, y: np.array([y[1], -amp*shape(v)[0]*y[0], y[0]**-2])
    for i in range(N):
        v = v0 + i*dv; k1 = F(v, y); k2 = F(v+dv/2, y+dv/2*k1); k3 = F(v+dv/2, y+dv/2*k2); k4 = F(v+dv, y+dv*k3)
        y = y + dv/6*(k1 + 2*k2 + 2*k3 + k4); out.append(y)
    out = np.array(out); vv = v0 + dv*np.arange(N + 1); vs = np.clip(a*s, vv[0], vv[-1])
    e, ep, tau = (np.interp(vs, vv, out[:, j]) for j in range(3))
    assert out[:, 0].min() > .5                                          # no focal point of the wave fronts in the window
    pad = 8*n; w = 2*np.pi*np.arange(pad//2)/(pad*ds); dw = w[1]; tot = 0.
    m, gw = np.polynomial.legendre.leggauss(40); step = 20.
    for b in range(60):                                                    # m from 0 to 1200
        for x, g in zip(m, gw):
            mm = step*(b + (x + 1)/2)
            amplitude = ch*a*(-ep/e**2 - 1j*mm/a*e**-3)*np.exp(-1j*mm*tau/a)
            # e^{-iws} with w > 0 and phase e^{-i m tau}: positive frequencies of the state against e^{-iws}
            ft = np.fft.fft(amplitude, pad)[:pad//2]*ds
            tot += g*step/2*(np.sum(w*abs(ft)**2)*dw + dw**2/12*abs(ft[0])**2)      # trapezoid sum with the correction at w = 0
    return -tot/(8*np.pi**3)
def local(a, amp, sq=1.):
    f, f2 = shape(a*s)
    return flat + np.sum(ch**2*a**4*(amp*f2/60 - sq*7*(amp*f)**2/60))*ds/(8*np.pi**2)
D = 3.                                                                     # delta
print("Part 1, plane wave. Flat space: bound %.6f" % flat)
z0 = modes(10., 0., 1., 0.); r = {}
for a in (5., 10., 20., 40.):
    r[a] = (modes(a, D/a**2, 1., .3*D/a) - z0, local(a, D/a**2) - flat)
    peak = np.max(ch**2*abs(a**2*D*shape(a*s)[1]/60))/(8*np.pi**2)
    print("  a = %2d   change of the bound by the curvature: mode sum %.7f   local formula %.7f   (the term with h'' before integration: up to %.3f)" % (a, *r[a], peak))
say("P1 flat space: mode sum equals the constant of Fewster and Roman", abs(z0/flat - 1) < 1e-5, "ratio - 1 = %.1e" % (z0/flat - 1))
say("P2 mode sum equals the local formula for a = 5, 10, 20, 40", all(abs(A - B) < 1e-3*abs(B) for A, B in r.values()))
say("P3 the mode sum does not depend on the family of wave fronts", abs(modes(10., D/100, 1.3, .06) - z0 - r[10.][0]) < 2e-3*abs(r[10.][0]))
say("P4 the change of the bound is O(delta + delta^2), uniformly in a", all(abs(A) < .01*(D + D*D) for A, B in r.values()))
say("P5 control: without the term 7h^2/60 the two do not agree", all(abs(A - local(a, D/a**2, 0.) + flat) > .04*abs(A) for a, (A, B) in r.items()))
big = [local(a, D/a) - flat for a in (40., 80., 160.)]
say("P6 control: with h = O(delta/a) in the place of O(delta/a^2) the change grows like a^2", big[2] < 3*big[1] < 0 and big[2] < 10*big[0], " ".join("%.2f" % x for x in big))

# ---- Part 2. Spherically symmetric metric eta + eps f dt^2, f = c cos(om t + .4) sin(k r)/(k r), at first order in eps. The tail of the retarded solution is exactly
#   V = -(1/2) d_a d'_b < hbar^{ab} >,   < F > = mean of F over the sphere in which the past light cone of p meets the future light cone of p'.
# For a plane wave exp(-iq.y): < F > = exp(-iq.(p+p')/2) sin(S)/S, S^2 = ((q.D)^2 - q^2 D^2)/4, D = p - p'. f is the mean of plane waves over the directions.
# Radial light ray r = R0 + v/sqrt2, R0 = 2a (it does not meet the centre), c = k R0, so f has the size 1 along the window.
X, G = np.polynomial.legendre.leggauss(500)
def gz(z):
    S = np.sqrt(np.maximum(z, .25)); sn, cs = np.sin(S), np.cos(S); q = z < .25
    g0 = np.where(q, 1 - z/6 + z**2/120 - z**3/5040 + z**4/362880 - z**5/39916800, sn/S)
    g1 = np.where(q, -1/6 + z/60 - z**2/1680 + z**3/90720 - z**4/7983360, (S*cs - sn)/(2*S**3))
    g2 = np.where(q, 1/60 - z/840 + z**2/30240 - z**3/1995840, (3*sn - 3*S*cs - S*S*sn)/(4*S**5))
    return g0, g1, g2
def tail(p, pp, om, k, c, At, As, mean=1.):
    """V/eps for hbar^{tt} = At f, hbar^{ii} = As f; p, pp = (u, v, R0) on the radial line. mean = 0 (a wrong formula): the value at the middle point in the place of < f >."""
    t, x = (p[0] + p[1])/2**.5, p[2] + (p[1] - p[0])/2**.5; tp, xp = (pp[0] + pp[1])/2**.5, pp[2] + (pp[1] - pp[0])/2**.5
    Dt, Dx = t - tp, x - xp; q2 = om*om - k*k; qD = om*Dt - k*X*Dx
    g0, g1, g2 = gz(mean*(qD**2 - q2*(Dt*Dt - Dx*Dx))/4)
    zt = .5*(qD*om - q2*Dt); zx = .5*(-qD*k*X + q2*Dx); zy2 = (.5*qD*k)**2*(1 - X*X)              # derivatives of S^2 with respect to D
    Dtt = -om*om/4*g0 - g2*zt**2 - g1*.5*(om*om - q2)
    Dss = -k*k/4*g0 - g2*(zx**2 + zy2) - g1*.5*(k*k + 3*q2)
    ph = np.cos(om*(t + tp)/2 + .4 - k*X*(x + xp)/2)
    return -.5*c*np.sum(G/2*ph*(At*Dtt + As*Dss))
# test of the formula: conformal factor A(t), hbar^{ab} = -2 f eta^{ab}, exact first order tail (1/2) mean of A''/A over [t'+(D-R)/2, t'+(D+R)/2]
om = 1.3; p, pp = (.4, 7., 0.), (.1, 1., 0.); t, x, tp, xp = [(p[0]+p[1])/2**.5, (p[1]-p[0])/2**.5, (pp[0]+pp[1])/2**.5, (pp[1]-pp[0])/2**.5]
lo, hi = tp + (t-tp-x+xp)/2, tp + (t-tp+x-xp)/2; ref = -.5*om*(np.sin(om*hi+.4) - np.sin(om*lo+.4))/(hi - lo)
print("Part 2, spherically symmetric metric, first order")
say("S1 the formula gives the known tail for a conformal factor A(t)", abs(tail(p, pp, om, 1e-9, 1., -2., 2.) - ref) < 1e-9, "%.9f %.9f" % (tail(p, pp, om, 1e-9, 1., -2., 2.), ref))
def sizes(a, V):
    """largest |V| and |d_v d_v' V| for pairs p, p' of the window; V(s, s', d, d') is the function at v = a s + d, v' = a s' + d'"""
    h = .02; m = [0., 0.]
    for sp in np.linspace(-.25, .2, 10):
        for t in (.02, .05, .1, .2, .3, .4, .5):
            s_ = sp + t
            if s_ > .2501 or a*t < .15: continue
            m[0] = max(m[0], abs(V(s_, sp, 0, 0)))
            m[1] = max(m[1], abs(V(s_, sp, h, h) - V(s_, sp, h, -h) - V(s_, sp, -h, h) + V(s_, sp, -h, -h))/(4*h*h))
    return m
def uniform(R): return all(R[a][0] < .05*a**2 for a in (5., 10., 20., 40.)) and R[40.][1] < 1.4*max(R[5.][1], R[10.][1]) < .5
def show(name, make, wrong=None):
    R = {a: sizes(a, make(a)) for a in (5., 10., 20., 40.)}
    for a in R: print("  a = %2d   |V|/(eps a^2) %.5f   |d_v d_v' V|/eps %.5f" % (a, R[a][0]/a**2, R[a][1]))
    say(name + ": V = O(eps a^2) and d_v d_v' V = O(eps), uniformly in a", uniform(R))
    if wrong is None: return
    W = {a: sizes(a, wrong(a)) for a in (5., 10., 20., 40., 80., 160.)}
    say(name + ", control: with the value at the middle point in the place of the mean the same test fails, and d_v d_v' V grows like a^2", not uniform(W) and W[160.][1] > 2.8*W[80.][1] > 2.8**2*W[40.][1], " ".join("%.3f" % W[a][1] for a in W))
for om, k in ((1.7, .9), (1., 1.8), (1.2, 1.2)):
    P = lambda a, s, d: (s/a, a*s + d, 2*a)
    sph = lambda a: lambda s, sp, d, dp: tail(P(a, s, d), P(a, sp, dp), om, k, 2*a*k, .5, .5)
    mid = lambda a: lambda s, sp, d, dp: tail(P(a, s, d), P(a, sp, dp), om, k, 2*a*k, .5, .5, 0.)
    print("  f with om = %.1f, k = %.1f" % (om, k)); show("S2", sph, mid)
# ---- Part 3. Metric 2 du dv - dx^2 + eps cos(nu v + .4) cos(x) dv^2, first order in eps: V = (1/8) Dv^2 g''(S^2) cos(nu (v + v')/2 + .4) on x = x' = 0,
# g(z) = sin(sqrt z)/sqrt z, S^2 = (nu^2 Dv^2 + 2 Du Dv)/4. Here V has the full size eps a^2 that the paper admits (nu = 0).
print("Part 3, metric that depends on v and x, first order")
for nu in (0., .3, 1.):
    def wave(a): return lambda s, sp, d, dp: float((a*(s-sp)+d-dp)**2/8*gz(np.array([(nu*nu*(a*(s-sp)+d-dp)**2 + 2*(s-sp)/a*(a*(s-sp)+d-dp))/4]))[2][0]*np.cos(nu*(a*(s+sp)+d+dp)/2 + .4))
    def mid(a): return lambda s, sp, d, dp: (a*(s-sp)+d-dp)**2/480*np.cos(nu*(a*(s+sp)+d+dp)/2 + .4)
    print("  nu = %.1f" % nu); show("X1", wave, mid if nu else None)
print("RESULT ALL CHECKS PASSED" if bad == 0 else "RESULT CHECKS FAILED")
raise SystemExit(bad > 0)
