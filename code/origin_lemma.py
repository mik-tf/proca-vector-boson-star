"""Leading coefficient at r=0 of J = U mu_g - p_g V, U = 2 eps p_e + x p', V = 2 eps mu_e + mu + x mu'."""
import sympy as sp
x,e,g=sp.symbols('x epsilon gamma'); O=11
unk=[]; 
def ser(n,c0,ks):
    s=c0
    for k in ks: c=sp.Symbol(f'{n}{k}'); unk.append(c); s+=c*x**k
    return s
def tr(f,n): return sp.series(sp.expand(f),x,0,n).removeO()
y=ser('y',1,[2,4]); d=ser('d',0,[2,4]); m=ser('m',0,[3,5]); p=ser('p',0,[3,5,7])
n=1-e*m/x; A=1/n; w=g-d*(1+e*g)+m/x; q=A*w; W=1+e*q; S=p**2/x**2
eqs=[sp.diff(p,x)-x**2*y, sp.diff(m,x)-((W+1)*S+e*n*x**2*y**2), sp.diff(d,x)-2*(1-e*d)*(A*W*S/x+e*x*y**2), sp.diff(y,x)+e*A*(m/x**2-S/x)*y+A*q*p/x**2]
co=[]
for f,k in zip(eqs,(7,5,4,4)):
    P=sp.Poly(tr(f,k),x); co+=[c for c in P.all_coeffs() if c!=0]
sol=sp.solve(co,unk,dict=True)
print('solutions',len(sol)); s=sol[0]
p=p.subs(s); m=m.subs(s)
U=2*e*sp.diff(p,e)+x*sp.diff(p,x); V=2*e*sp.diff(m,e)+m+x*sp.diff(m,x)
J=sp.expand(U*sp.diff(m,g)-sp.diff(p,g)*V)
for k in range(6,9): print(k,sp.factor(J.coeff(x,k)))
print('p5',sp.factor(p.coeff(x,5)),'m3',m.coeff(x,3),'m5',sp.factor(m.coeff(x,5)))
