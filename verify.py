"""Sufficient inequalities for magnetic stability at alpha = 2/15.
Run with standard IEEE binary64 NumPy and Python-FLINT. See certificate.md.
"""
from math import comb
from flint import arb, ctx
import numpy as np

ctx.prec = 100
pi = arb.pi()
a = arb(2)/15
b = arb(948)/1000
lam = arb(72)/1000
v = 2/pi
K = arb(1892)/1000
D = 27/(512*(K-a*arb(168)/100)**3)
g = [arb(x)/1000 for x in (1000,782,678,350,173,0,0)]
u = [arb(x)/1000 for x in (1000,1470,2044,3882,2780)]
N = 5000
B = 4740
U = 2000


def constants():
    r = arb(561)/500
    p = (2*r.log()).sqrt()
    i = r*(2*pi).sqrt()*(p/arb(2).sqrt()).erfc()-r*r*pi.sqrt()*p.erfc()
    j = -arb(20)/21+arb(2557)/4620*arb(2).sqrt()+arb(9)/44*(1+arb(2).sqrt()).log()
    b0 = r*r*i**3*j/((2*pi)*(2*pi).sqrt())
    assert b0 > 0 and (arb(315)/832)**3 > K**3*32*b0
    t = arb(1865)/1000
    assert 3*t/5 + pi*(59-25*arb(5).sqrt())/(5*t*t) < arb(168)/100
    assert arb(1)/100 < D < arb(12)/1000
    print("Kinetic coefficient >= 1.892 and indirect coefficient <= 1.68.")


def bern(x, c):
    n = len(c)-1
    return sum(c[j]*comb(n,j)*x**j*(1-x)**(n-j) for j in range(n+1))


def wt(x):
    return arb(1)/2000+(1-x)**2*bern(x,u)


def poly(x, c):
    return sum(t*x**j for j,t in enumerate(c))


def dif(c):
    return [j*c[j] for j in range(1,len(c))]


def coefficients():
    c = [sum(u[j]*comb(4,j)*comb(6-j,i-j)*(-1)**(i-j)
             for j in range(min(i,4)+1)) for i in range(7)]
    P = [-t for t in c[1:]]
    for j in range(1,7):
        for i in range(1,j-1,2):
            P[i] -= c[j]*j/(j-1-i)
    h = dif(c)
    Q = [-sum(h[:j+1])/2 for j in range(5)]
    T = [t*(-1)**i/2 for i,t in enumerate(h)]
    L = h[1::2]
    return P,Q,T,L


P,Q,T,L = coefficients()


def xlog(x):
    if x > 0:
        return x*x.log()
    assert x < arb(1)/10
    return (x.upper()*x.upper().log()).union(arb(0))


def centered(x, c):
    m = x.mid()
    return poly(m,c)+poly(x,dif(c))*(x-m)


def W(lo, hi):
    x = lo.union(hi)
    F = (centered(x,P)+centered(x,Q)*xlog(1-x)
         +centered(x,T)*(1+x).log()+centered(x*x,L)*xlog(x))
    m = x.mid()
    dw = -2*(1-x)*bern(x,u)+(1-x)**2*4*bern(x,[u[j+1]-u[j] for j in range(4)])
    w = wt(m)+dw*(x-m)
    assert w>0
    return 2*F/(pi*b*w)


def upper(x):
    f = float(x.upper())
    assert np.isfinite(f) and arb(f+1.e-12)>x
    return f+1.e-12


def psi(t):
    return (1-bern(t,g))*pi/2


def theta():
    assert 0<B<N and 1000*B==948*N
    assert all(0<=g[i+1]<g[i] for i in range(5))
    assert all(abs(g[i+2]-2*g[i+1]+g[i])*15*pi/b**2<12 for i in range(5))
    assert all(abs(g[i+1]-g[i])*3*pi/b<4 for i in range(6))
    mids = [min(arb(2*i+1)/(2*B),arb(1)) for i in range(N)]
    val = np.array([float(psi(t).mid()) for t in mids])
    assert all(abs(psi(t)-arb(p))<arb("1e-15") for t,p in zip(mids,val))
    dd = [-3*pi*bern(t,[g[j+1]-g[j] for j in range(6)])/b for t in mids]
    deriv = np.array([upper(t) for t in dd])
    h = []
    for i in range(N):
        r = (arb(i)/N).union(arb(i+1)/N)
        h.append(((913*r-1151*r*r)/1000).exp()/(r+arb(1)/1000))
    htop = np.array([upper(t) for t in h])
    ih = np.array([upper(1/t) for t in h])
    assert all(arb(x)>0 for x in htop) and all(arb(x)>0 for x in ih)
    out = []
    j = np.arange(N,dtype=np.float64)
    for k in range(0,N,64):
        i = j[k:k+64,None]
        # psi is C1 across b and has second derivative bounded by 12 a.e.
        diff = abs(val[k:k+64,None]-val)
        d = np.where(i==j,deriv,diff*N/np.maximum(abs(i-j),1))
        d += 12/(2*N)+1.e-9
        # absolute variation of psi on two half cells <= 4/N
        z = np.maximum(0,(diff-4/N-1.e-12)/2)
        sinc = 1-z*z/6+(z*z)*(z*z)/120
        M = d*sinc/2*(j+1)/(i+j+1)
        M = M*M
        M[(i>=B)&(j>=B)]=0
        out.extend((8/np.pi/N*np.sum(M*htop,axis=1)*ih[k:k+64])*(1+1.e-9)+1.e-12)
    return out


def shell_table():
    angles = theta()
    Vs, Es, hs, ts = [], [], [], []
    for i in range(N):
        l = arb(i)/N
        r = arb(i+1)/N
        span = l.union(r)
        z = arb(i)/B
        t = arb(i+1)/B
        p = psi(z) if i<B else pi/2
        q = psi(t) if i<B else pi/2
        s = p.sin().union(q.sin())
        c = p.cos().union(q.cos())
        w = W(z,t) if i<B else 0
        hin = ((872-268*span)/1000).exp()/(span+arb(2)/1000)
        if i<B:
            d = arb(2)/5*(1-span**2)
            if i:
                d=d.min((1-span)**2/(2*span*(1+span**2)))
            selfcost = (1/(2*(1-span**2))-d)*c*c*a
            far = 2*(1-s)/(pi*hin*(1-span**2))
        else:
            selfcost=far=0
        E = c*c*w-arb(angles[i])-selfcost-far+lam*(1-span**2)*s*s
        E -= v*s*s/span if i else v*(4**2)*span
        if i<175:
            assert E>0,(i,E)
            eps=E.lower()/2
            V=arb(0)
        else:
            eps=arb(0)
            if i<B:
                eps=max(arb(0),E.lower())+s*s*((-410-4829*z+11*z*z)/1000).exp()
                eps=eps.lower()
                assert eps>0
            V=((eps-E)/s**2).max(arb(0))
        Vs.append(upper(V))
        Es.append(upper(1/eps) if i<B else 0)
        hs.append(upper(hin))
        ts.append(upper(1-s))
    assert min(Vs)>0 and max(Vs)<3 and min(Es[:B])>0 and max(Es)<1000
    return list(map(np.array,(Vs,Es,hs,ts)))


def exterior(V,E,h,t):
    j=(np.arange(B)+1.0)/N
    ts,vs=[],[]
    for k in range(0,U,64):
        m=(np.arange(k,min(k+64,U))[:,None]+1.0)/U
        y=m*j
        y=y*y
        d2=(1-y)*(1-y)
        m2=m[:,0]*m[:,0]
        A=2/np.pi+4*m2/np.pi/N*np.sum((t[:B]*h[:B]*j*j)/d2,axis=1)
        vs.extend(A*A*A*A*upper(D))
        numer=(t[:B]*t[:B]*E[:B]*j*j)*(3+10*y+3*y*y)
        ts.extend(4*m2*m2/(3*np.pi*np.pi*np.pi*N)*np.sum(numer/(d2*d2*d2),axis=1))
    G=1/(4*pi**3*a)
    F=[arb(0)]
    ext=arb(0)
    for v4,om in zip(vs,ts):
        x=arb(v4)*(1+arb("1e-9"))+arb("1e-12")
        y=arb(om)*(1+arb("1e-9"))+arb("1e-12")
        F.append(F[-1]+(G+x-y)/U)
        ext+= 4*pi*x/U
    tail=F[-1]
    ray=arb(0)
    for j in reversed(range(U)):
        tail=tail.min(F[j])
        ray+=2*pi*tail/U
    ray+=2*pi*tail
    inner=4*pi*D/(3*N**3)*sum(arb(t)**4*(3*j*j+3*j+1) for j,t in enumerate(V))
    sc=lam**2/(5*a)
    assert ray-sc-inner-ext > arb(3)/1000
    print("interior, screening, exterior, gain (per spin)")
    print(*(f"{float(x.mid()):.6f}" for x in (inner,sc,ext,ray)))
    print("Certified margin per spin > 0.003.")


def reduction(V):
    R=128
    S=125
    A=96
    assert N%S==0
    j=np.arange(1,S+1)[None,:].astype(float)
    W=V.reshape(S,-1).min(axis=1)
    H=np.arange(1,A+1).astype(float)[:,None]/A
    # For r in [i/R,(i+1)/R], s in [(j-1)/S,j/S] and angle variable in ((k-1)/A,k/A].
    assert 122*1000 >= 948*R and D > arb(113)/10000
    for i in range(122):
        r=i/R
        s=(j-1)/S
        delta=np.maximum(abs(r+1/R-s),abs(r-j/S))
        distance2=delta*delta+4*(r+1/R)*j/S*H
        image2=(1-r*s)*(1-r*s) +4*(r+1/R)*j/S*H
        x=np.sqrt(distance2)
        y=np.sqrt(image2)
        G=(1-(r+1/R)*(r+1/R))*(1-(j/S)*(j/S))/(x*y*(x+y))
        C=np.minimum(W,2/15*G)
        P=C*(2*W-C)*(W*W+(W-C)*(W-C))
        benefit=8*np.pi*.0113*(P*(3*j*j-3*j+1)).sum()/(3*S**3*A)/(2/15)
        demand=min(.4*(1-r*r),.5*(1-r)*(1-r)/(max(r,1e-8)*(1+r*r)))
        assert benefit-demand>0.02
    print("Conditional Green discount exceeds its target by at least 0.019.")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    assert np.finfo(np.float64).nmant==52
    assert abs(pi-arb(np.pi))<arb("1e-15")
    constants()
    table=shell_table()
    reduction(table[0])
    exterior(*table)
    print("PASS at alpha = 2/15.")
