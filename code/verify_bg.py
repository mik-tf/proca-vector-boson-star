# First-principles check: Einstein-Proca (8 pi G = 2, mu = 1), general spherical time dependence.
# Claim: with P = r^2 (d_r A_t - d_t A_r)/sqrt(NA), H = sqrt(A/N):
#   A_t = P'/(r^2 H), A_r = H Pdot/r^2, and T^mu_nu(t,r block) = that of a scalar P with weight 1/r^4.
import sympy as sp
t,r,th=sp.symbols('t r theta',positive=True); ph=sp.symbols('phi')
N=sp.Function('N',positive=True)(t,r); A=sp.Function('A',positive=True)(t,r)
X=[t,r,th,ph]
g=sp.diag(-N,A,r**2,r**2*sp.sin(th)**2); gi=g.inv()
Gam=[[[sum(gi[a,d]*(sp.diff(g[d,b],X[c])+sp.diff(g[d,c],X[b])-sp.diff(g[b,c],X[d])) for d in range(4))/2 for c in range(4)] for b in range(4)] for a in range(4)]
def Ric(b,c):
    return sum(sp.diff(Gam[a][b][c],X[a])-sp.diff(Gam[a][b][a],X[c])+sum(Gam[a][a][d]*Gam[d][b][c]-Gam[a][c][d]*Gam[d][b][a] for d in range(4)) for a in range(4))
R=sp.Matrix(4,4,lambda i,j:Ric(i,j)); Rs=sum(gi[i,i]*R[i,i] for i in range(4))
G=lambda i,j: sp.simplify(R[i,j]-g[i,j]*Rs/2)
# real and imaginary parts are additive in T; check one real component
at=sp.Function('a_t')(t,r); ar=sp.Function('a_r')(t,r)
av=[at,ar,0,0]
F=sp.Matrix(4,4,lambda i,j: sp.diff(av[j],X[i])-sp.diff(av[i],X[j]))
Fu=gi*F*gi.T; F2=sum(F[i,j]*Fu[i,j] for i in range(4) for j in range(4)); A2=sum(gi[i,i]*av[i]**2 for i in range(4))
# S = R/(16 pi G) - F Fbar/4 - A Abar/2  => T = F_ma F_n^a - g F2/4 + A_m A_n - g A2/2
T=lambda i,j: sum(F[i,a]*F[j,a]*gi[a,a] for a in range(4))-g[i,j]*F2/4+av[i]*av[j]-g[i,j]*A2/2
H=sp.sqrt(A/N); P=sp.Function('P')(t,r)
sq=sp.sqrt(N*A)*r**2
E=(sp.diff(at,r)-sp.diff(ar,t))
# Proca: nabla_mu F^{mu nu} = A^nu
for n,nm in((0,'t'),(1,'r')):
    e=sum(sp.diff(sq*Fu[m,n],X[m]) for m in range(2))-sq*gi[n,n]*av[n]
    Pd=r**2*E/sp.sqrt(N*A)
    claim = sp.diff(Pd,r)-r**2*H*at if n==0 else sp.diff(Pd,t)-r**2/H*ar
    print('Proca',nm,[sp.simplify(e/claim)])
sub={}
def dual(ex):
    s=sp.Symbol('s_E'); ex=ex.subs(sp.diff(at,r), s+sp.diff(ar,t)); ex=ex.subs(s,sp.sqrt(N*A)*P/r**2)
    return ex.subs(at,sp.diff(P,r)/(r**2*H)).subs(ar,H*sp.diff(P,t)/r**2)
Pr,Pt=sp.diff(P,r),sp.diff(P,t)
rho=(Pr**2/A+Pt**2/N+P**2)/(2*r**4); pr=(Pr**2/A+Pt**2/N-P**2)/(2*r**4)
print('rho',sp.simplify(dual(T(0,0))/N-rho),'pr',sp.simplify(dual(T(1,1))/A-pr),'Ttr',sp.simplify(dual(T(0,1))-Pr*Pt/r**4))
print('Gtt',sp.simplify(G(0,0)/N-sp.diff(r*(1-1/A),r)/r**2))
print('Gsum',sp.simplify(G(0,0)/N+G(1,1)/A-(sp.diff(A,r)/A+sp.diff(N,r)/N)/(r*A)))
print('Gtr',sp.simplify(G(0,1)-sp.diff(A,t)/(A*r)))
