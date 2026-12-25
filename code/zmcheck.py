# Every static variation (dp,dH,dA,dy,dw) solves the Omega=0 pulsation system v''=Bv'+(Vs+B'/2)v
import sympy as sp, pickle, random
exec(open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'zeromode.py')).read().split("Y=(pr")[0])
V0,B=pickle.load(open('puls.pkl','rb'))
C=sp.Symbol('C',positive=True)
f=lambda M:sp.Matrix(M).subs({s:{'r':r,'w':w,'A':A,'H':H,'p':p,'y':y,'C':H**2/A}[s.name] for s in sp.Matrix(M).free_symbols})
V0,B=f(V0),f(B)
Y=(pr*dp-r**3*(dA/A)/2)/(w*r**2*H)
v=sp.Matrix([dp/(r*sp.sqrt(H)), r*Y/(p*sp.sqrt(H))])
v1=v.applyfunc(D); v2=v1.applyfunc(D); Bp=B.applyfunc(D)
def res(sg,V,B,Bp): return v2-(sg*B*v1+(V+sg*Bp/2)*v)
for t in range(3):
    sub={k:sp.Rational(random.randint(2,30),random.randint(5,20)) for k in (r,w,A,p,y,dA,dH,dp,dy,dw)}; sub[H]=sp.Rational(random.randint(2,6),3)**2
    print([ [sp.simplify(z) for z in res(sg,V0,B,Bp).subs(sub)] for sg in (1,)])
