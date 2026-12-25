"""Independent mpmath cross-check of the certificate (30 digits, no code shared with proca_cert.c).

Unscaled Einstein-Proca system in the areal radius r, unknowns F=2m, sigma, p, y=A_t and the charge Q
(M and Q are integrated separately), Taylor integration of order 24, secant shooting in the frequency.
For every slab centre it tests that gamma, M^2, Q^2 and omega^2 lie in the certified hexadecimal
intervals, that y has one zero and p none, and that the number of zeros of the Jacobian
d(p,F)/d(f0,w) equals the printed index.  Usage: python3 mpcheck.py a_O2.txt b_O2.txt part(0|1)
"""
import sys,re
from mpmath import mp,mpf,sqrt,fdot
mp.dps=30; N=24; XE=mpf(14)
def conv(a,b,k): return fdot(a[:k+1],b[k::-1])
def step(r,u,w2,w,h):
    F,s,p,y,Q=[[v] for v in u]
    # 1/r series
    ri=[1/r]
    for k in range(N): ri.append(-ri[-1]/r)
    r2=[sum(ri[j]*ri[k-j] for j in range(k+1)) for k in range(N)]
    Fr=[];n=[];A=[];H=[];is_=[];pp=[];g=[];g2=[];wa=[];wa2=[];y2=[];ny2=[];E=[]
    for k in range(N):
        Fr.append(conv(F,ri,k)); n.append((1 if k==0 else 0)-Fr[k])
        if k==0: A.append(1/n[0]); is_.append(1/s[0])
        else:
            A.append(-fdot(n[1:k+1],A[k-1::-1])*A[0]); is_.append(-fdot(s[1:k+1],is_[k-1::-1])*is_[0])
        H.append(conv(A,is_,k))                       # H=A/sigma
        g.append(conv(p,ri,k)); g2.append(conv(g,g,k)) # p/r
        wa.append(conv(H,g,k)); wa2.append(conv(wa,wa,k)) # H p/r
        hy=conv(H,y,k); pp.append(hy)                 # p'/r^2
        y2.append(conv(pp,pp,k)); 
        # rates
        dp=r*r*pp[k]+(2*r*pp[k-1] if k>0 else 0)+(pp[k-2] if k>1 else 0)
        z=lambda a:r*r*a[k]+(2*r*a[k-1] if k>0 else 0)+(a[k-2] if k>1 else 0)
        E.append(conv(n,y2,k))
        dF=z(E)+w2*fdot(n[:k+1],wa2[k::-1])+g2[k]
        t1=[r*y2[j]+(y2[j-1] if j>0 else 0) for j in range(k+1)] # r (p'/r^2)^2
        t2=conv(wa2,ri,k); T.append(t1[k]+w2*t2) if k else T.__setitem__(slice(None),[t1[0]+w2*t2])
        ds=conv(s,T,k)
        # y' = p (sigma - w^2 H)/r^2
        c.append(s[k]-w2*H[k]) if k else c.__setitem__(slice(None),[s[0]-w2*H[0]])
        gr.append(conv(g,ri,k)) if k else gr.__setitem__(slice(None),[conv(g,ri,0)])
        dy=conv(gr,c,k); dQ=w*conv(wa,g,k)
        for a,d in ((F,dF),(s,ds),(p,dp),(y,dy),(Q,dQ)): a.append(d/(k+1))
    out=[]
    for a in (F,s,p,y,Q):
        v=a[N]
        for k in range(N-1,-1,-1): v=v*h+a[k]
        out.append(v)
    return out
T=[];c=[];gr=[]
def run(f0,w,eps,traj=False):
    w2=w*w; q=sqrt(eps); r=mpf('1e-5')/q
    u=[f0*f0*r**3/3,1+f0*f0*r*r/2,f0*r**3/3,f0-f0*(w2-1)*r*r/6,w*f0*f0*r**5/45]; X=mpf('1e-5'); tr=[]
    while X<XE:
        h=min(X/4,mpf('0.125'),XE-X); u=step(r,u,w2,w,h/q); X+=h; r=X/q
        if XE-X<mpf('1e-20'): X=XE
        tr.append((X,u))
    F,s,p,y,Q=u; A=1/(1-F/r); k=sqrt(A*(1-w2*A/s**2)); 
    mis=A/s*r*r*y+(k-1/r)*p
    return (mis,u,r,tr)
def main():
    seen=set(); bad=0; tests=0; lines=[]
    for f in sys.argv[1:3]:
        P=None
        for l in open(f):
            if l.startswith('POINT'): P=l.split()
            m=re.match(r'slab +(\d+).*INDEX (-?\d+)',l)
            if m and P and int(m[1]) not in seen: seen.add(int(m[1])); lines.append((int(m[1]),int(m[2]),P))
    part=int(sys.argv[3])
    for i,idx,P in lines:
        if i%2!=part: continue
        eps=mpf(P[1]); f0=eps**mpf(1.5); H=[mpf(float.fromhex(t)) for t in (P[3],P[4],P[6],P[7],P[9],P[10],P[12],P[13])]
        fun=lambda g:run(f0,sqrt(1+eps*g),eps)
        g0=(H[0]+H[1])/2; g1=g0+mpf('1e-7'); m0=fun(g0)[0]; m1=fun(g1)[0]
        for _ in range(3):
            if m1==m0: break
            g2=g1-m1*(g1-g0)/(m1-m0); g0,m0=g1,m1; g1=g2; R=fun(g1); m1=R[0]
            if abs(g1-g0)<mpf('1e-18'): break
        F,s,p,y,Q=R[1]; w=sqrt(1+eps*g1); val=(g1,F*F/4,Q*Q,w*w/s**2)
        ok=[H[2*j]<=val[j]<=H[2*j+1] for j in range(4)]
        ys=[t[1][3] for t in R[3]]; ny=sum(a*b<0 for a,b in zip(ys,ys[1:])); np_=sum(t[1][2]<=0 for t in R[3])
        d=mpf('1e-10'); a=run(f0*(1+d),w,eps)[3]; b=run(f0,w*(1+d),eps)[3]
        a2=run(f0*(1-d),w,eps)[3]; b2=run(f0,w*(1-d),eps)[3]
        Js=[(x[1][2]-X[1][2])*(z[1][0]-Z[1][0])-(z[1][2]-Z[1][2])*(x[1][0]-X[1][0]) for x,X,z,Z in zip(a,a2,b,b2) if x[0]>mpf('0.5')]
        nj=sum(u*v<0 for u,v in zip(Js,Js[1:])); ok+=[ny==1,np_==0]+([nj==idx] if idx>=0 else []); ok.append(F/2<Q)
        tests+=len(ok); bad+=ok.count(False)
        print("slab %2d eps %s M %s Q %s om2 %s nodes(y) %d index %d cert %d %s"%(i,P[1],mp.nstr(F/2,14),mp.nstr(Q,14),mp.nstr(val[3],14),ny,nj,idx,'ok' if all(ok) else 'VIOLATION '+str(ok)),flush=True)
    print("part",part,"tests",tests,"violations",bad)
main()
