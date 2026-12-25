# Radial pulsations of Proca stars in the dual variable P=r^2 E. 8piG=2, mu=1.
import sympy as sp, pickle
r,w,Om2=sp.symbols('r w Om2',positive=True)
A,C,H,p,y=sp.symbols('A C H p y',positive=True)   # C=1/N, H^2=A C, p'=r^2 H F =: r^2 y
W=w**2*C
X=A*(W*p**2/A*A)/A   # placeholder, unused
S=(r**2*y)**2        # p'^2
# lam'+nu' = (2/r^3)(p'^2 + H^2 w^2 p^2);  (r(1-1/A))' = (1/r^2)(p'^2/A + w^2 C p^2 + p^2)
m1=(S/A+W*p**2+p**2)/r**2
lamp=A*(m1-(1-1/A))/r
nup=(2/r**3)*(S+H**2*w**2*p**2)-lamp
dp=r**2*y
dH=H*(lamp-nup)/2
ddp=(2/r+dH/H)*dp - H**2*w**2*p + A*p
dy=(ddp-2*r*y)/r**2
bg={A:A*lamp,C:-C*nup,H:dH,p:dp,y:dy}
def red(e): 
    return sp.factor(sp.together(sp.expand(sp.together(e)).subs(C,H**2/A)))
def D(e): return sp.diff(e,r)+sum(sp.diff(e,k)*v for k,v in bg.items())
u,u1,Y,Y1=sp.symbols('u u1 Y Y1'); u2,Y2=sp.symbols('u2 Y2')
def DD(e): return D(e)+sp.diff(e,u)*u1+sp.diff(e,Y)*Y1+sp.diff(e,u1)*u2+sp.diff(e,Y1)*Y2
dl=(2/r**3)*(dp*u-w*r**2*H*Y)
# theta_t = r^2 Y'/(H p^2) + w dH/H + 2 w u/p ; |Pdot|^2 lin = w^2 p^2*2*(u/p) - 2 w p^2 theta_t
h=sp.Symbol('h')  # dH/H
th=r**2*Y1/(H*p**2)+w*h+2*w*u/p
# delta(lam'+nu') = (2/r^3)[2p'u' + H^2(2 w^2 p u - 2 w p^2 th + 2 h w^2 p^2)]
dsum=sp.expand((2/r**3)*(2*dp*u1+H**2*(2*w**2*p*u-2*w*p**2*th+2*h*w**2*p**2)))
assert sp.simplify(sp.diff(dsum,h))==0
hp=DD(dl)-dsum/2
equ=u2-(2/r+dH/H)*u1-hp*dp+w**2*H**2*u-2*w*H*r**2*Y1/p-4*w**2*H**2*u-A*u-A*dl*p+H**2*Om2*u
eqY=(p**2/(r**2*H))*(DD(r**2*Y1/(H*p**2)+2*w*u/p)+w*hp)+Om2*Y
eqY=sp.expand(eqY*H**2)
# hamiltonian constraint consistency (independent): delta of (r(1-1/A))'
con=DD(r*dl/A)-(1/r**2)*(2*dp*u1/A-S*dl/A+ (H**2/A)*(2*w**2*p*u-2*w*p**2*th+2*h*w**2*p**2) - (H**2/A)*w**2*p**2*dl +2*p*u)
# delta(|Pdot|^2/N): 1/N=C=H^2/A so delta C/C=2h-dl
print('constraint',sp.simplify(red(con)))
sol=sp.solve([equ,eqY],[u2,Y2],dict=True)[0]
g1=1/(r*sp.sqrt(H)); g2=r/(p*sp.sqrt(H))
v=[g1*u,g2*Y]
vp=[DD(e) for e in v]
vpp=[DD(e).subs(sol) for e in vp]
a,b,a1,b1=sp.symbols('a b a1 b1')
inv=sp.solve([v[0]-a,v[1]-b,vp[0]-a1,vp[1]-b1],[u,Y,u1,Y1],dict=True)[0]
ex=[sp.expand(sp.together(e.subs(inv))) for e in vpp]
B=sp.Matrix(2,2,lambda i,j: red(sp.diff(ex[i],[a1,b1][j])))
V=sp.Matrix(2,2,lambda i,j: red(sp.diff(ex[i],[a,b][j])))
print('B',B)
# v''=B v'+V v ; B=-2Q antisym => self-adjoint iff V+V^T.. : V - B'/2 symmetric
Bp=B.applyfunc(D)
Vs=(V-Bp/2).applyfunc(red)
print('B+B^T',(B+B.T).applyfunc(sp.simplify)); print('asym',sp.simplify(Vs[0,1]-Vs[1,0]))
print('Om2 weight',Vs.applyfunc(lambda e: sp.simplify(sp.diff(e,Om2))))
V0=Vs.subs(Om2,0).applyfunc(sp.simplify)
for i,j in((0,0),(0,1),(1,1)): print('V',i,j,sp.collect(sp.expand(V0[i,j]),w))
pickle.dump((V0,B),open('puls.pkl','wb'))
