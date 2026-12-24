# flatstate.py: checks on examples, in floating point, for Sections 5 and 6 of the paper. No step of a proof rests on it.
# Part 1: the state in closed form in flat space, Theorem 6(b). Part 2: the waves of Lemmas 10 and 12 in one metric e^{2f(t)} eta, for w = 1/10, 1/20, 1/40.
# A control is a wrong formula or a changed example that has to be rejected.
import numpy as np
bad=0
def ok(n,c):
    global bad; bad+=(not c); print(('ok   ' if c else 'FAIL ')+n,flush=True)
rng=np.random.default_rng(5); pi=np.pi
# Part 1. f=(w/pi) int p e^{-wp} chi_p dp; g_w=(w^3/2)p^2e^{-wp}; a=2/(pi w^2); u=int_p^oo g_w; int u=3/w
w=.37; p=np.linspace(0,80/w,400001); I=lambda y: float(np.sum((y[1:]+y[:-1])/2)*(p[1]-p[0]))
c=w/pi*p*np.exp(-w*p); gw=w**3/2*p**2*np.exp(-w*p); a=2/(pi*w**2); u=np.exp(-w*p)*(1+w*p+(w*p)**2/2)
ok('norm 1',abs(4*pi**2*I(c**2/np.maximum(p,1e-30))-1)<1e-6); ok('c p = a g_w, int g_w = 1',np.allclose(c*p,a*gw) and abs(I(gw)-1)<1e-6); ok('int u = 3/w',abs(I(u)*w/3-1)<1e-6)
# positivity on the span of t and the waves psi_j=d/dp(Psi_p) (complex z_j): W-W_sq = al X^2 - be Y^2 - a^2 tanh z t^2 + be a^2 (3/w) int u |z|^2 ; X+iY=a(t+int u z)
m=60; pp=(np.arange(m)+.5)*(12/w)/m; dp=pp[1]-pp[0]; uu=np.exp(-w*pp)*(1+w*pp+(w*pp)**2/2); s=uu.sum()*dp
def lowest(z,fac=1.,fq=1.):
    al=1-np.exp(-2*z); be=np.exp(2*z)-1; X=np.r_[1.,uu*dp,0*uu]; Y=np.r_[0.,0*uu,uu*dp]
    M=al*np.outer(X,X)-be*np.outer(Y,Y); M[0,0]-=fac*np.tanh(z); d=np.r_[0.,uu*dp,uu*dp]*s*be*fq; M+=np.diag(d)
    q=np.r_[1.,1/np.sqrt(uu*dp*s),1/np.sqrt(uu*dp*s)]; return np.linalg.eigvalsh(M*np.outer(q,q))[0]
ok('difference of the two states >= 0 for z = .1, .3466, 1, 2', all(lowest(z)>-1e-12 for z in (.1,.5*np.log(2),1,2)))
ok('control rejected: t-term larger by 1/100', lowest(.5,1.01)<-1e-5); ok('control rejected: Q smaller by 1/100', lowest(.5,1.,.99)<-1e-5)
# tensor: waves with gradient -i s q_a e^{-ips}: T = <s^2 q_a q_b>; exact averages on a product quadrature of the sphere
ct,wt=np.polynomial.legendre.leggauss(8); ph=2*pi*np.arange(16)/16
q=np.array([[1,np.sqrt(1-x*x)*np.cos(f),np.sqrt(1-x*x)*np.sin(f),x] for x in ct for f in ph]); wq=np.repeat(wt/2/16,16)
def S(y): s_=q@np.array([y[0],-y[1],-y[2],-y[3]]); return np.einsum('i,i,ia,ib->ab',wq,s_**2,q,q)
z=.5*np.log(2); A=2*np.tanh(z)/pi**2; B=36*(np.exp(2*z)-1)/pi**2   # times w^-4, w^-6;  T=-A delta+B<s^2qq>
ok('A=2/(3pi^2), B=36/pi^2 at e^{2z}=2; optimum of tanh z/(e^{2z}-1)^{2/3}', abs(A-2/3/pi**2)<1e-14 and abs(B-36/pi**2)<1e-13 and all(np.tanh(z)/(np.exp(2*z)-1)**(2/3)>=np.tanh(x)/(np.exp(2*x)-1)**(2/3) for x in np.linspace(.01,4,800)))
mx=0
for _ in range(4000):
    y=rng.normal(size=4); y/=np.linalg.norm(y)/rng.random()**.25; T=S(y); mx=max(mx,abs(T).max())
    e=1e-3; 
    for k in range(4):
        d=np.eye(4)[k]*e; mx=max(mx,abs(S(y+d)-S(y-d)).max()/(2*e),abs(S(y+d)-2*S(y)+S(y-d)).max()/e**2) if _<200 else mx
ok('all derivatives of <s^2qq> at most 2 on the unit ball: %.4f'%mx, mx<=2+1e-5)
cst=2*A/(2*B)**(2/3); ok('-T_kk(0) = %.4f M^(2/3), M = 2B/w^6'%cst, cst>.0359 and A<B)
ok('energy inequality on the time axis: A=%.4f <= %.4f'%(A,1.0604*(16*pi**2)**(-1/3)*B**(2/3)), A<=1.0604*(16*pi**2)**(-1/3)*B**(2/3))
# Part 2. chi=e^{i xi x}h(p,t), h''+2f'h'+p^2h=0, h=e^{-ipt}A.  D=d_p-c0-c1 L^2 ; at x=0: d_tD chi=F, d_jD chi=i q_j G
de=.3; X=np.linspace(-1,1,33); X=np.cos(pi*np.arange(33)/32)   # Chebyshev points
def fp(t):
    if abs(t)>=3.4: return 0.
    r=t/3.4; b=np.exp(1-1/(1-r*r)); db=b*(-2*r/(1-r*r)**2)/3.4; return de*(db*(1+.8*np.sin(2*t))+b*1.6*np.cos(2*t))
def solve(pmax,num):
    k=np.exp(np.linspace(np.log(.5),np.log(pmax),num)); y=np.array([1+0*k,0*k,0*k,0*k],complex)   # A,A',A_p,A_p'
    def rhs(t,y):
        g=2*fp(t); A,V,P,W=y; return np.array([V,2j*k*V-g*(V-1j*k*A),W,2j*k*W+2j*V-g*(W-1j*k*P-1j*A)])
    ts=np.sort(np.r_[X,0.]); out={}; t=-3.5; h0=1.2/pmax
    for te in np.unique(np.round(ts,12)):
        n=max(1,int(np.ceil((te-t)/h0))); h=(te-t)/n
        for _ in range(n):
            a1=rhs(t,y); a2=rhs(t+h/2,y+h/2*a1); a3=rhs(t+h/2,y+h/2*a2); a4=rhs(t+h,y+h*a3); y=y+h/6*(a1+2*a2+2*a3+a4); t+=h
        out[te]=y.copy()
    return k,out
def cut(x,lo,hi):
    r=np.clip((x-lo)/(hi-lo),1e-9,1-1e-9); return 1/(1+np.exp(np.clip(1/r-1/(1-r),-500,500)))
def tensor(k,out,w,mode='full'):
    A,V,P,W=out[0.]; v0=V-1j*k*A; v0p=W-1j*A-1j*k*P; v1=1j*k*A; v1p=1j*A+1j*k*P   # t=0
    c0=v0p/v0; c1=.5*(v1p/v1-c0) if mode!='no c1' else 0*k
    n=w**-5*k**-4.*(1-cut(w*k,2,4))*cut(k,.5,1); res=[]
    if 'band' in mode: n=w**-5*k**-4.*np.exp(-((w*k-1)/.05)**2)   # one frequency 1/w only: nothing is averaged over p
    for te in np.round(X,12):
        A,V,P,W=out[te]; e=np.exp(-1j*k*te); h=e*A; hp=e*P-1j*te*h; ht=e*(V-1j*k*A); htp=e*(W-1j*A-1j*k*P)-1j*te*ht
        F=htp-c0*ht; G=h+k*hp-c0*k*h-2*k*c1*h
        if mode=='band real': F=F.real*np.sqrt(2); G=(1j*G).real*np.sqrt(2)
        y=n*k**2*(abs(F)**2+abs(G)**2)*k; x=np.log(k); res.append(float(np.sum((y[1:]+y[:-1])/2*np.diff(x))))
    return np.array(res),c1,k
def cheb(v): N=len(v)-1; j=np.arange(N+1); g=np.ones(N+1); g[0]=g[-1]=.5; return np.array([2/N*g[m]*np.sum(g*v*np.cos(pi*m*j/N)) for m in range(N+1)])
rows=[]
for w in (1/10,1/20,1/40):
    k,out=solve(4/w,3000); T,c1,_=tensor(k,out,w); i0=16; co=abs(cheb(w**6*T)); Tn,_,_=tensor(k,out,w,'no c1'); cb,cr=[abs(cheb(w**6*tensor(k,out,w,m)[0])) for m in ('band','band real')]
    rows.append((w**6*T[0],w**4*T[i0],co[14:].max()/co.max(),w**4*Tn[i0],cb[14:].max()/cb.max(),cr[14:].max()/cr.max(),np.max(abs(c1*k**2)[k>5])))
    print('w=1/%d: w^6T(1)=%.4f  w^4T(0)=%.2e  high Chebyshev part=%.1e | without c1: w^4T(0)=%.2e | one frequency: high part=%.1e, its real parts only: %.1e | max p^2|c1|=%.3f'%((round(1/w),)+rows[-1]),flush=True)
r=np.array(rows)
ok('T(0)=0 to rounding',np.all(r[:,1]<1e-6)); ok('size w^-6, bounded',r[:,0].max()/r[:,0].min()<1.5); ok('smooth on the scale 1, uniformly in w',np.all(r[:,2]<2e-4) and r[2,2]<3*r[0,2]+1e-6)
ok('one frequency 1/w: smooth, too',np.all(r[:,4]<2e-4)); ok('p^2 c1 bounded and not zero',.01<r[2,6]<3); ok('control rejected: without c1 the value at 0 grows like 1/w',r[2,3]>1.7*r[1,3]>2.8*r[0,3]>0); ok('control rejected: real parts only are not smooth',np.all(r[:,5]>.02))
print('RESULT '+('CHECKS FAILED' if bad else 'ALL CHECKS PASSED'))
