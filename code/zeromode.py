# Zero-frequency pulsations = parameter derivatives of the static family; first law.
import sympy as sp
r,w,A,H,p,y=sp.symbols('r w A H p y',positive=True)
dA,dH,dp,dy,dw=sp.symbols('dA dH dp dy dw')   # arbitrary static variation (at fixed r)
S=(r**2*y)**2; pr=r**2*y
src=(S/A+H**2*w**2*p**2/A+p**2)/r**2
lamp=(src-(1-1/A))*A/r; nup=(2/r**3)*(S+H**2*w**2*p**2)-lamp
bg={A:A*lamp,H:H*(lamp-nup)/2,p:pr}
bg[y]=sp.expand(((2/r+bg[H]/H)*pr-H**2*w**2*p+A*p-2*r*y)/r**2)
var={A:dA,H:dH,p:dp,y:dy,w:dw}
def V(e): return sum(sp.diff(e,k)*v for k,v in var.items())
def D(e): return sp.diff(e,r)+sum(sp.diff(e,k)*v for k,v in bg.items())+sum(sp.diff(e,var[k])*V(bg[k]) for k in bg)
Y=(pr*dp-r**3*(dA/A)/2)/(w*r**2*H)
q=w*H*p**2/r**2
print("Y' + delta(w H p^2/r^2) =",sp.simplify(sp.expand(D(Y)+V(q))))
