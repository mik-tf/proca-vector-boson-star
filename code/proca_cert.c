/* Certificate for ground-state Einstein-Proca (spin-1) boson stars.
 *
 * Elements E: polynomials in (s,t) with binary64 coefficients plus a ball r,
 *   sum c[j][k] s^j t^k + (anything of l1 norm <= r),
 * in the Banach algebra of absolutely convergent power series on the closed
 * unit bidisc.  eps = e0 + SIG s, gamma = ghat(s) + TAU t.
 * The whole program runs with MXCSR rounding toward +infinity.  Coefficients
 * are plain floating-point numbers whose rounding errors are bounded and
 * moved into r; every norm and every r is an upper bound.
 */
#include <stdio.h>
#include <string.h>
#include "proca_seed.h"
#define NS 10
#define NT 2
#define N 26
#define SIG 0x1p-6
#define SINV 64.0
#define TAU 0x1p-20
#define UL 0x1p-52
#define TINY 0x1p-1000
#define NSLAB 39
#define MAXST 400
#ifndef XEND
#define XEND 14.0
#endif
#define NCELL 16

/* Fault injection for code/sabotage.py. SABOTAGE is 0 in the certificate build, where every FLT(k) is the constant 0. */
#ifndef SABOTAGE
#define SABOTAGE 0
#endif
#define FLT(k) (SABOTAGE==(k))
static void set_ru(void){ unsigned c=0x1F80u|0x4000u; __asm__ __volatile__("ldmxcsr %0"::"m"(c)); }
static double ab(double x){ return x<0?-x:x; }
static double mx(double a,double b){ return a>b?a:b; }

typedef struct { double c[NS+1][NT+1]; double r; } E;

static E zero(void){ E a; memset(&a,0,sizeof a); return a; }
static E cst(double v){ E a=zero(); a.c[0][0]=v; return a; }
static E ball(double v,double r){ E a=cst(v); a.r=r; return a; }
static double nrm(const E*a){ double s=a->r; int j,k; for(j=0;j<=NS;j++)for(k=0;k<=NT;k++) s+=ab(a->c[j][k]); return s; }
static double nm(E a){ return nrm(&a); }
static E add(E a,E b){ E o; double e=0; int j,k;
  for(j=0;j<=NS;j++)for(k=0;k<=NT;k++){ double v=a.c[j][k]+b.c[j][k]; o.c[j][k]=v; if(a.c[j][k]!=0&&b.c[j][k]!=0) e+=ab(v)*(2*UL); }
  o.r=a.r+b.r+e; return o; }
static E neg(E a){ int j,k; for(j=0;j<=NS;j++)for(k=0;k<=NT;k++) a.c[j][k]=-a.c[j][k]; return a; }
static E sub(E a,E b){ return add(a,neg(b)); }
/* In scl, dvs and resc the flag nz is read off the input, before scaling, so that
 * an underflow to zero still leaves its absolute error TINY in the ball. */
/* multiplication by the exact double v */
static E scl(E a,double v){ double n=0; int j,k,nz=(a.r!=0); for(j=0;j<=NS;j++)for(k=0;k<=NT;k++){ if(a.c[j][k]!=0)nz=1; a.c[j][k]*=v; n+=ab(a.c[j][k]); }
  a.r=a.r*ab(v)+n*(2*UL)+(nz?TINY:0); return a; }
/* division by an exact double v>0 */
static E dvs(E a,double v){ double n=0; int j,k,nz=(a.r!=0); for(j=0;j<=NS;j++)for(k=0;k<=NT;k++){ if(a.c[j][k]!=0)nz=1; a.c[j][k]/=v; n+=ab(a.c[j][k]); }
  a.r=a.r/v+n*(2*UL)+(nz?TINY:0); return a; }
static E adds(E a,double v){ return add(a,cst(v)); }
/* o += a*b */
static void mac(E*o,const E*a,const E*b){
  double ra[NS+1],rb[NS+2],ca[NT+1],cb[NT+2],na=0,nb=0,tr=0; int i,j,k,l;
  for(k=0;k<=NT;k++)ca[k]=cb[k]=0;
  for(j=0;j<=NS;j++){ ra[j]=rb[j]=0; for(k=0;k<=NT;k++){ double x=ab(a->c[j][k]),y=ab(b->c[j][k]); ra[j]+=x; ca[k]+=x; rb[j]+=y; cb[k]+=y; } na+=ra[j]; nb+=rb[j]; }
  if((na==0&&a->r==0)||(nb==0&&b->r==0)) return;
  rb[NS+1]=0; for(j=NS;j>=0;j--) rb[j]+=rb[j+1];
  cb[NT+1]=0; for(k=NT;k>=0;k--) cb[k]+=cb[k+1];
  for(j=1;j<=NS;j++) tr+=ra[j]*rb[NS+1-j];
  for(k=1;k<=NT;k++) tr+=ca[k]*cb[NT+1-k];
  double on=0;
  for(i=0;i<=NS;i++) if(ra[i]!=0) for(j=0;j<=NS-i;j++) for(k=0;k<=NT;k++){ double x=a->c[i][k]; for(l=0;l<=NT-k;l++) o->c[i+j][k+l]+=x*b->c[j][l]; }
  for(j=0;j<=NS;j++)for(k=0;k<=NT;k++) on+=ab(o->c[j][k]);
  /* at most 33 products and 34 additions touch one coefficient */
  o->r+=tr+a->r*(nb+b->r)+na*b->r+(40*UL)*(na*nb+on)+TINY;
}
static E mul(E a,E b){ E o=zero(); mac(&o,&a,&b); return o; }
static int FAIL=0;
static E inv(E a){ E p=a,c; int i; double e,n; p.r=0; c=cst(1/a.c[0][0]);
  for(i=0;i<7;i++){ E q=sub(cst(2),mul(p,c)); c=mul(c,q); c.r=0; }
  { E q=sub(cst(1),mul(a,c)); e=nm(q); } n=nrm(&c);
  if(!(e<0.9)){ FAIL=1; c.r=1e300; return c; }
  { double d=-(e-1); c.r=n*e/d; } return c; }
static void conv(E*o,const E*a,const E*b,int k){ int i; for(i=0;i<=k;i++) mac(o,&a[i],&b[k-i]); }
static void conv1(E*o,const E*a,const E*b,int k){ int i; for(i=1;i<=k;i++) mac(o,&a[i],&b[k-i]); }

/* ---- one slab ---- */
static E EP,GA,EG; /* eps, gamma, 1+eps*gamma */
enum {MU,DD,PP,YY,HH,BB,NV};
typedef struct { double x0,h; E u[NV][N+1]; E q[N+1]; } Step;
static Step ST[MAXST]; static int nst;
static E ZC[N+1],ZM[N+1]; /* origin series of p/x^3, mu/x^3 in zeta=z/z1 */
static E ZY[N+1];
#define Z1 0.0625
#define XS 0.25

/* right-hand side with x an element (ball in x) */
static void rhs(E x,const E*u,E*f){
  E ix=inv(x),mx1=mul(u[MU],ix),n=sub(cst(1),mul(EP,mx1)),A=inv(n);
  E w=add(sub(GA,mul(u[DD],EG)),mx1),q=mul(A,w),W=adds(mul(EP,q),1);
  E px=mul(u[PP],ix),S=mul(px,px),y2=mul(u[YY],u[YY]),xy=mul(x,y2),x2y=mul(x,xy);
  E G=mul(sub(mx1,S),ix);
  f[MU]=add(mul(adds(W,1),S),mul(EP,mul(n,x2y)));
  f[DD]=scl(mul(sub(cst(1),mul(EP,u[DD])),add(mul(A,mul(W,mul(S,ix))),mul(EP,xy))),2);
  f[PP]=mul(x,mul(x,u[YY]));
  f[YY]=neg(add(mul(EP,mul(A,mul(G,u[YY]))),mul(mul(A,q),mul(px,ix))));
  f[HH]=neg(mul(A,mul(G,adds(mul(EP,u[HH]),1))));
  f[BB]=add(mul(S,sub(q,scl(u[HH],2))),mul(n,x2y));
}
/* geometric factor: sum_{k>N} rat^k with derivative allowance, rat=1/4 */
static double geom(void){ double r=1; int i; for(i=0;i<=N;i++) r*=0.25; return r*4; }

static int origin(E*u){
  static E y[N+1],d[N+1],h[N+1],c[N+1],m[N+1],b[N+1],n[N+1],A[N+1],w[N+1],q[N+1],W[N+1],W1[N+1],c2[N+1],y2[N+1],ny[N+1],wc[N+1],Aw[N+1],o1[N+1],g[N+1],q1[N+1],h1[N+1],Ag[N+1],in[N+1],q2[N+1]; int k,i;
  double z=Z1,rho=4*Z1; E h0;
  /* a priori box on |z|<=rho */
  double dy=.3,dd=.3,dh=.3,mm=.3; 
  /* h0 = g/(2+eps h0) */
  { E c0=scl(GA,.5); for(i=0;i<60;i++){ c0=mul(GA,inv(adds(mul(EP,c0),2))); c0.r=0; }
    h0=c0; h0.r=0x1p-34; { E im=mul(GA,inv(adds(mul(EP,h0),2))); if(!(nm(sub(im,c0))<0x1p-34)){FAIL=1;return 0;} h0=im; } }
  int ok=0;
  for(i=0;i<60&&!ok;i++){
    E Y=ball(1,dy),Dd=ball(0,dd),H=h0,M=ball(0,mm),C=ball(0,nm(Y)/3),Z=ball(0,rho); H.r+=dh;
    E nn=sub(cst(1),mul(EP,mul(Z,M))),AA=inv(nn),ww=add(sub(GA,mul(Dd,EG)),mul(Z,M)),qq=mul(AA,ww),WW=adds(mul(EP,qq),1),cc=mul(Z,mul(C,C)),yy=mul(Y,Y);
    if(FAIL) return 0;
    double fm=nm(add(mul(adds(WW,1),cc),mul(EP,mul(nn,yy))))/3;
    double fd=rho*nm(mul(sub(cst(1),mul(EP,Dd)),add(mul(AA,mul(WW,cc)),mul(EP,yy))));
    double fy=rho*nm(add(mul(EP,mul(AA,mul(sub(M,cc),Y))),mul(AA,mul(qq,C))))*.5;
    double fh=rho*nm(mul(AA,mul(sub(M,cc),adds(mul(EP,H),1))))*.5;
    double fb=nm(add(mul(cc,sub(qq,scl(H,2))),mul(nn,yy)))/3;
    ok=fm<mm&&fd<dd&&fy<dy&&fh<dh;
    if(ok){ double t=geom(); 
      /* store tails (sup bounds times rat^(N+1)) */
      u[YY]=ball(0,dy*t);u[DD]=ball(0,dd*t);u[HH]=ball(0,dh*t);u[MU]=ball(0,mm*t);u[BB]=ball(0,fb*t);u[PP]=ball(0,(1+dy)/3*t); }
    else { if(!(fm<mm))mm=fm*1.1; if(!(fd<dd))dd=fd*1.1; if(!(fy<dy))dy=fy*1.1; if(!(fh<dh))dh=fh*1.1; }
  }
  if(!ok){FAIL=1;return 0;}
  y[0]=cst(1); d[0]=cst(0); h[0]=h0;
  for(k=0;k<=N;k++){ E t;
    c[k]=dvs(y[k],2*k+3);
    in[k]=k?scl(m[k-1],z):cst(0);               /* z m */
    n[k]=neg(mul(EP,in[k])); if(k==0) n[0]=add(n[0],cst(1));
    if(k==0) A[0]=inv(n[0]); else { t=zero(); conv1(&t,n,A,k); A[k]=neg(mul(A[0],t)); }
    w[k]=sub(in[k],mul(d[k],EG)); if(k==0) w[0]=add(w[0],GA);
    q[k]=zero(); conv(&q[k],A,w,k);
    W[k]=mul(EP,q[k]); if(k==0)W[0]=adds(W[0],1); W1[k]=k?W[k]:adds(W[0],1);
    t=zero(); if(k) conv(&t,c,c,k-1); c2[k]=scl(t,z);  /* z c^2 */
    y2[k]=zero(); conv(&y2[k],y,y,k); ny[k]=zero(); conv(&ny[k],n,y2,k);
    t=mul(EP,ny[k]); conv(&t,W1,c2,k); m[k]=dvs(t,2*k+3);
    q2[k]=sub(q[k],scl(h[k],2)); t=ny[k]; conv(&t,c2,q2,k); b[k]=dvs(t,2*k+3);
    wc[k]=zero(); conv(&wc[k],W,c2,k); Aw[k]=mul(EP,y2[k]); conv(&Aw[k],A,wc,k);
    o1[k]=neg(mul(EP,d[k])); if(k==0)o1[0]=adds(o1[0],1);
    g[k]=sub(m[k],c2[k]); Ag[k]=zero(); conv(&Ag[k],A,g,k);
    q1[k]=zero(); conv(&q1[k],A,q,k);
    h1[k]=mul(EP,h[k]); if(k==0)h1[0]=adds(h1[0],1);
    if(k<N){ t=zero(); conv(&t,o1,Aw,k); d[k+1]=dvs(scl(t,z),k+1);
      t=zero(); conv(&t,Ag,y,k); t=mul(EP,t); conv(&t,q1,c,k); y[k+1]=neg(dvs(scl(t,z*.5),k+1));
      t=zero(); conv(&t,Ag,h1,k); h[k+1]=neg(dvs(scl(t,z*.5),k+1)); }
  }
  y[N].r+=u[YY].r; d[N].r+=u[DD].r; h[N].r+=u[HH].r; m[N].r+=u[MU].r; b[N].r+=u[BB].r; c[N].r+=u[PP].r;
  { E sy=y[N],sd=d[N],sh=h[N],sm=m[N],sb=b[N],sc=c[N];
    for(k=N-1;k>=0;k--){ sy=add(sy,y[k]);sd=add(sd,d[k]);sh=add(sh,h[k]);sm=add(sm,m[k]);sb=add(sb,b[k]);sc=add(sc,c[k]); }
    u[YY]=sy;u[DD]=sd;u[HH]=sh;u[MU]=scl(sm,XS*XS*XS);u[BB]=scl(sb,XS*XS*XS);u[PP]=scl(sc,XS*XS*XS); }
  memcpy(ZC,c,sizeof ZC); memcpy(ZM,m,sizeof ZM); memcpy(ZY,y,sizeof ZY);
  return !FAIL;
}

static int step(E*u,double x0,double h,Step*st){
  static E n[N+1],A[N+1],w[N+1],W[N+1],W1[N+1],mx1[N+1],g[N+1],px[N+1],S[N+1],Sx[N+1],y2[N+1],xy[N+1],x2y[N+1],nx[N+1],AW[N+1],tt[N+1],o1[N+1],Ag[N+1],q1[N+1],pxx[N+1],h1[N+1],q2[N+1],gg[N+1];
  double rho=4*h,del[NV],f; E bx[NV],F[NV]; int i,k,ok=0; E (*v)[N+1]=st->u; E*q=st->q;
  st->x0=x0; st->h=h;
  for(i=0;i<NV;i++) bx[i]=u[i];
  rhs(ball(x0,rho),bx,F); if(FAIL) return 0;
  for(i=0;i<NV;i++) del[i]=1.3*rho*nrm(&F[i])+0x1p-60;
  for(k=0;k<60&&!ok;k++){ for(i=0;i<NV;i++){ bx[i]=u[i]; bx[i].r+=del[i]; }
    rhs(ball(x0,rho),bx,F); if(FAIL) return 0; ok=1;
    for(i=0;i<NV;i++){ f=rho*nrm(&F[i]); if(!(f<del[i])){ ok=0; del[i]=1.05*f; } } }
  if(!ok) return 0;
  for(i=0;i<NV;i++) v[i][0]=u[i];
#define DIVX(o,a,k) o[k]=dvs(k?sub(a[k],scl(o[k-1],h)):a[k],x0)
#define MULX(o,a,k) o[k]=k?add(scl(a[k],x0),scl(a[k-1],h)):scl(a[k],x0)
  for(k=0;k<=N;k++){ E t;
    DIVX(mx1,v[MU],k);
    n[k]=neg(mul(EP,mx1[k])); if(!k)n[0]=adds(n[0],1);
    if(!k)A[0]=inv(n[0]); else { t=zero(); conv1(&t,n,A,k); A[k]=neg(mul(A[0],t)); }
    w[k]=sub(mx1[k],mul(v[DD][k],EG)); if(!k)w[0]=add(w[0],GA);
    q[k]=zero(); conv(&q[k],A,w,k);
    W[k]=mul(EP,q[k]); if(!k)W[0]=adds(W[0],1); W1[k]=k?W[k]:adds(W[0],1);
    DIVX(px,v[PP],k); DIVX(pxx,px,k);
    S[k]=zero(); conv(&S[k],px,px,k); DIVX(Sx,S,k);
    y2[k]=zero(); conv(&y2[k],v[YY],v[YY],k); MULX(xy,y2,k); MULX(x2y,xy,k);
    nx[k]=zero(); conv(&nx[k],n,x2y,k);
    AW[k]=zero(); conv(&AW[k],A,W,k);
    tt[k]=mul(EP,xy[k]); conv(&tt[k],AW,Sx,k);
    o1[k]=neg(mul(EP,v[DD][k])); if(!k)o1[0]=adds(o1[0],1);
    gg[k]=sub(mx1[k],S[k]); DIVX(g,gg,k); Ag[k]=zero(); conv(&Ag[k],A,g,k);
    q1[k]=zero(); conv(&q1[k],A,q,k);
    h1[k]=mul(EP,v[HH][k]); if(!k)h1[0]=adds(h1[0],1);
    q2[k]=sub(q[k],scl(v[HH][k],2));
    if(k<N){
      t=mul(EP,nx[k]); conv(&t,W1,S,k); v[MU][k+1]=dvs(scl(t,h),k+1);
      t=zero(); conv(&t,o1,tt,k); v[DD][k+1]=dvs(scl(t,2*h),k+1);
      t=scl(v[YY][k],x0*x0); if(k)t=add(t,scl(v[YY][k-1],2*x0*h)); if(k>1)t=add(t,scl(v[YY][k-2],h*h));
      v[PP][k+1]=dvs(scl(t,h),k+1);
      t=zero(); conv(&t,Ag,v[YY],k); t=mul(EP,t); conv(&t,q1,pxx,k); v[YY][k+1]=neg(dvs(scl(t,h),k+1));
      t=zero(); conv(&t,Ag,h1,k); v[HH][k+1]=neg(dvs(scl(t,h),k+1));
      t=nx[k]; conv(&t,S,q2,k); v[BB][k+1]=dvs(scl(t,h),k+1); } }
  { double g0=geom(); for(i=0;i<NV;i++) v[i][N].r+=del[i]*g0; }
  for(i=0;i<NV;i++){ E s=v[i][N]; for(k=N-1;k>=0;k--) s=add(s,v[i][k]); u[i]=s; }
  return !FAIL;
}

static E resc(E a,double T){ int j,nz=0; double f=0; for(j=0;j<=NS;j++){ if(a.c[j][1]!=0||a.c[j][2]!=0)nz=1; a.c[j][1]*=T; a.c[j][2]*=T*T; f+=ab(a.c[j][1])+ab(a.c[j][2]); } a.r+=f*(8*UL)+(nz?TINY:0); return a; }

typedef struct { double k0,kp,R,R1,R2,dmu,dd,db,bal,W,A,q,wn,eps,X,bmin,G; } Tail;
/* tail on [X,inf) for |s|<=1, |t|<=T: t is replaced by T t everywhere, also in
 * gamma and 1+eps gamma, so that the unit ball of t covers |t|<=T throughout. */
static int tail(const E*u0,double T,double k0,Tail*o){
  E u[NV],ga=resc(GA,T),eg=resc(EG,T); int i,it; double X=XEND,kp=k0*0.5,z0,R,R1,R2,dmu=0,dd=0,en=nm(EP),Eh=0,bal=0; double ak=0,bk=0,An=1,Wn=1,qn=0,wn=0,Gn=0,H;
  for(i=0;i<NV;i++) u[i]=resc(u0[i],T);
  if(!(-((-kp)*X)>=1))return 0; /* k'X>=1: used for d_t p in the profile tail */
  z0=nm(u[PP])/X; R=1.5*z0; R1=k0*R;
  for(it=0;it<200;it++){
    R2=R1+R/X;
    { E m=u[MU],d=u[DD]; m.r+=dmu; d.r+=dd; ak=bk=An=Wn=qn=wn=Gn=0;
      for(i=0;i<16;i++){ E v=ball((2*i+1)/32.0,1/32.0),xi=dvs(v,X),mxx=mul(m,xi),nn=sub(cst(1),mul(EP,mxx)),A=inv(nn);
        E w=add(sub(ga,mul(d,eg)),mxx),q=mul(A,w),W=adds(mul(EP,q),1),G=mul(mxx,xi); G.r+=nrm(&xi)*R*R;
        E a=neg(mul(EP,mul(A,G))),b=sub(add(scl(mul(xi,xi),2),mul(a,xi)),mul(A,q)); double kk=k0*k0; E bb=add(b,ball(-kk,kk*(2*UL)));
        if(FAIL)return 0;
        ak=mx(ak,nm(a)); bk=mx(bk,nm(bb)); An=mx(An,nm(A)); Wn=mx(Wn,nm(W)); qn=mx(qn,nm(q)); wn=mx(wn,nm(w)); Gn=mx(Gn,nm(G)); } }
    Eh=ak*R1+bk*R; { double den=-(kp*kp-k0*k0),s=-(-k0-kp); double Rn=z0+Eh/den; bal=Eh/s; double R1n=k0*R+bal;
      double mn=((Wn+1)*R*R+en*(1+en*(nm(u[MU])+dmu)/X)*R2*R2)/(2*kp),dn=2*(1+en*(nm(u[DD])+dd))*(An*Wn*R*R+en*R2*R2)/(X*2*kp);
      if(Rn<R&&R1n<R1&&mn<dmu&&dn<dd){
        o->k0=k0;o->kp=kp;o->R=R;o->R1=R1;o->R2=R2;o->dmu=dmu;o->dd=dd;o->bal=bal;o->W=Wn;o->A=An;o->q=qn;o->wn=wn;o->eps=en;o->X=X;o->bmin=-(bk-k0*k0*(1-0x1p-40));o->G=Gn;
        /* |h| on the tail: h' = -A G (1+eps h), int A|G| <= A*(mu/X + R^2/(2k'X)) */
        { double I=An*((nm(u[MU])+dmu)/X+R*R/(2*kp*X)); if(!(en*I<0.5))return 0; double L=-(en*I-1); H=(nm(u[HH])+I)/L; }
        o->db=((qn+2*H)*R*R+(1+en*(nm(u[MU])+dmu)/X)*R2*R2)/(2*kp);
        return -(-o->bmin+2/(X*X)*(1+0x1p-40)+ak/X)>0; }
      if(!(R<1e3))return 0;
      if(!(Rn<R))R=Rn*1.02; if(!(R1n<R1))R1=R1n*1.02; if(!(mn<dmu))dmu=mn*1.05; if(!(dn<dd))dd=dn*1.05; } }
  return 0; }

/* ---- intervals [-m,hi] ---- */
typedef struct { double m,h; } I;
static I ii(double lo,double hi){ I a; a.m=-lo; a.h=hi; return a; }
static I iadd(I a,I b){ a.m+=b.m; a.h+=b.h; return a; }
static I ineg(I a){ I b; b.m=a.h; b.h=a.m; return b; }
static I imul(I a,I b){ /* a=[-a.m,a.h] */
  double p1=a.m*b.m,p2=(-a.m)*b.h,p3=a.h*(-b.m),p4=a.h*b.h; double hi=mx(mx(p1,p2),mx(p3,p4));
  p1=a.m*(-b.m);p2=a.m*b.h;p3=a.h*b.m;p4=(-a.h)*b.h; I o; o.h=hi; o.m=mx(mx(p1,p2),mx(p3,p4)); return o; }
static I iball(double r){ I a; a.m=r;a.h=r; return a; }
/* branch function: polynomial in s plus sup-ball; and its t-derivative */
typedef struct { double c[NS+1]; double r; } B;
static B brv(const E*a,double T){ B o; int j; double r=a->r; for(j=0;j<=NS;j++){ o.c[j]=a->c[j][0]; r+=ab(a->c[j][1])*T+ab(a->c[j][2])*(T*T); } o.r=r; return o; }
static B brt(const E*a,double T){ B o; int j; double r=a->r*1.5; for(j=0;j<=NS;j++){ o.c[j]=a->c[j][1]; r+=ab(a->c[j][2])*(2*T); } o.r=r; return o; }
static I bv(const B*a,I s){ I o=iball(0); int j; for(j=NS;j>=0;j--) o=iadd(imul(o,s),ii(a->c[j],a->c[j])); return iadd(o,iball(a->r)); }
static I bd(const B*a,I s){ I o=iball(0); int j; for(j=NS;j>=1;j--){ double v=a->c[j]*j,w=(-a->c[j])*j; I q; q.m=w;q.h=v; o=iadd(imul(o,s),q);} return iadd(o,iball(a->r*1.5)); }
static I bdd(const B*a,I s){ I o=iball(0); int j; for(j=NS;j>=2;j--){ double v=a->c[j]*(j*(j-1)),w=(-a->c[j])*(j*(j-1)); I q; q.m=w;q.h=v; o=iadd(imul(o,s),q);} return iadd(o,iball(a->r*8)); }
static I pev(const I*p,int n,I x){ I o=p[n]; int i; for(i=n-1;i>=0;i--) o=iadd(imul(o,x),p[i]); return o; }

static double e0;
static I epsI(I s){ return iadd(ii(e0,e0),imul(s,ii(SIG,SIG))); }

static int integrate(E*u){ double x=XS; nst=0; if(!origin(u))return 0;
  while(x<XEND){ double h=x<.5?.03125:(x<1?.0625:(x<2?.125:.15625)); if(h>XEND-x)h=XEND-x; int tr=0; E sv[NV]; memcpy(sv,u,sizeof sv);
    while(!step(u,x,h,&ST[nst])){ FAIL=0; memcpy(u,sv,sizeof sv); h*=.5; if(++tr>5){FAIL=1;return 0;} }
    if(FLT(12)&&x>4)u[YY].r=1;
    x+=h; nst++; if(nst>=MAXST){FAIL=1;return 0;} }
  return 1; }

static double GH[NS+1];
static void setgam(void){ int j; EP=cst(e0); EP.c[1][0]=SIG; GA=zero(); for(j=0;j<=NS;j++)GA.c[j][0]=GH[j]; GA.c[0][1]=TAU; EG=adds(mul(EP,GA),1); }
static E matchF(const E*u,double k0){ double k1=k0-1/XEND; E f=add(scl(u[YY],XEND*XEND),scl(u[PP],k1)); f.r+=nrm(&u[PP])*0x1p-50; return f; }
static int contr(E F,double T,double bal){ int j; double L=F.c[0][1],s=F.r+bal*XEND; for(j=0;j<=NS;j++){ s+=ab(F.c[j][0])+ab(F.c[j][2])*(T*T); if(j)s+=ab(F.c[j][1])*T; } return s<-((-ab(L))*T)&&-((-ab(L))*T)>s; }

/* ---- outward decimals. An endpoint v is printed as a decimal d with d <= v (dn) or d >= v (up). The candidate is
   read back with strtod; strtod is monotone, so a read-back strictly below (above) v proves d < v (d > v). Equality
   is accepted only when the exact decimal expansion of v ends at the printed digits. The hex value is the record. ---- */
#include <stdlib.h>
static char OB[16][64]; static int ob;
static int exactdec(const char*b,double v){ static char x[1200]; char*q; snprintf(x,sizeof x,"%.1080f",v); q=x+strlen(x); while(q>x&&q[-1]=='0')*--q=0; if(q>x&&q[-1]=='.')*--q=0;
  { char y[64]; if(strchr(b,'e'))return 0; snprintf(y,sizeof y,"%s",b); if(strchr(y,'.')){ q=y+strlen(y); while(q>y&&q[-1]=='0')*--q=0; if(q>y&&q[-1]=='.')*--q=0; } return !strcmp(x,y); } }
static const char*od(double v,int dir,const char*f,double ulp){ char*b=OB[ob++&15]; int k; for(k=0;k<8;k++){ double w; snprintf(b,64,f,v+dir*k*ulp); w=strtod(b,0); if(dir<0?w<v:w>v)return b; if(w==v&&exactdec(b,v))return b; } fprintf(stderr,"outward print failed\n"); exit(3); }
static double p10(int n){ char b[16]; snprintf(b,sizeof b,"1e%d",n); return strtod(b,0); }
/* n decimals after the point */
static const char*fx(double v,int dir,int n){ char f[16]; snprintf(f,sizeof f,"%%.%df",n); return od(v,dir,f,p10(-n)); }
/* n significant digits in exponent form */
static const char*ex(double v,int dir,int n){ char f[16],b[64]; int e; if(v==0)return "0"; snprintf(b,sizeof b,"%.17e",v); e=atoi(strchr(b,'e')+1); snprintf(f,sizeof f,"%%.%de",n-1); return od(v,dir,f,p10(e-n+1)); }
#define DN(v,n) fx(v,-1,n)
#define UP(v,n) fx(v,1,n)


int main(int ac,char**av){ int is,i0=0,i1=NSLAB,all=1; set_ru();
  if(ac==3){ sscanf(av[1],"%d",&i0); sscanf(av[2],"%d",&i1); }
  I epsc=ii(1,0),Mmx2=iball(0); int state=0,ncrit=FLT(11)?1:0; I prevg=iball(0); double prevT=0; Tail ptl; memset(&ptl,0,sizeof ptl); I omc=iball(0),muc=iball(0),bc=iball(0);
  for(is=i0;is<i1;is++){ E u[NV]; int j,k,pass,ok; double k0=0; Tail tl,tu; double T=0,TU=0; e0=(2*is+1)*0x1p-7; FAIL=0;
    { E z,b0=zero(),b1=zero(); z=adds(dvs(scl(add(cst(e0),zero()),100),31),-1); EP=cst(e0);EP.c[1][0]=SIG; z=adds(dvs(scl(EP,100),31),-1);
      for(j=18;j>=1;j--){ E t=add(sub(scl(mul(z,b0),2),b1),cst(SEED[j])); b1=b0; b0=t; }
      z=add(sub(mul(z,b0),b1),cst(SEED[0])); for(j=0;j<=NS;j++)GH[j]=z.c[j][0]; }
    for(pass=0;pass<3;pass++){ setgam(); if(!integrate(u)){ printf("slab %d integrate FAIL nst %d\n",is,nst); break; }
      { double g=GA.c[0][0],d=u[DD].c[0][0],m=u[MU].c[0][0]/XEND,A=1/(1-e0*m),w=g-d*(1+e0*g); double a=-w,b=-(A*A)*(w+m); double v=(a+b)/2,r=1; for(j=0;j<30;j++)r=.5*(r+v/r); k0=(int)(r*1024)/1024.0; }
      if(pass<2){ E F=matchF(u,k0),a=F,l=zero(),q; for(j=0;j<=NS;j++){a.c[j][1]=a.c[j][2]=0; l.c[j][0]=F.c[j][1];} a.r=0; q=mul(a,inv(l)); for(j=0;j<=NS;j++)GH[j]-=q.c[j][0]*TAU; } }
    if(FLT(1)){ GH[0]+=TAU; setgam(); integrate(u); }
    ok=0;
    if(!FAIL){ E F=matchF(u,k0); T=0x1p-16; for(j=0;j<80;j++,T*=1.2) { if(T>.45)break; if(tail(u,T,k0,&tl)&&contr(F,T,tl.bal)){ ok=1; break; } } 
      if(ok){ TU=T; tu=tl; Tail t2; for(j=0;j<12;j++){ double q=TU*1.2; if(q<.45&&tail(u,q,k0,&t2)&&contr(F,q,t2.bal)) { TU=q; tu=t2; } else break; } } }
    if(!ok){ printf("slab %2d matching FAIL T=%g Fail=%d F0=%g L=%g rF=%g\n",is,T,FAIL,matchF(u,k0).c[0][0],matchF(u,k0).c[0][1],matchF(u,k0).r); all=0; continue; }
    /* glue with previous slab at the common endpoint s=-1/2 */
    { B gb; for(j=0;j<=NS;j++)gb.c[j]=GH[j]; gb.r=0; I dg=iadd(bv(&gb,ii(-.5,-.5)),ineg(prevg)); double df=mx(dg.m,dg.h); if(FLT(2))df+=TAU; /* encloses |ghat(-1/2)-ghat_prev(1/2)| */ int gl=1; if(is>i0){ gl=df+TAU*prevT<-(-TAU*TU)&&ptl.kp>=tu.kp&&ptl.R<=tu.R&&ptl.R1<=tu.R1&&ptl.dmu<=tu.dmu&&ptl.dd<=tu.dd; if(!gl) printf("kp %d R %g %g R1 %g %g dmu %g %g dd %g %g\n",ptl.kp>=tu.kp,ptl.R,tu.R,ptl.R1,tu.R1,ptl.dmu,tu.dmu,ptl.dd,tu.dd); } if(!gl){printf("glue FAIL %g T %g TU %g\n",df/TAU,prevT,TU); all=0;}
      prevg=bv(&gb,ii(.5,.5)); prevT=T; ptl=tl; }
    /* asymptotic data on the branch */
    B mu=brv(&u[MU],T),d=brv(&u[DD],T),b=brv(&u[BB],T); B muX=mu; mu.r+=tl.dmu; d.r+=tl.dd; b.r+=tl.db; if(FLT(3))for(j=0;j<=NS;j++)b.c[j]=-b.c[j];
    int vpos=1,vneg=1,bneg=1,vdn=1; double bmax=-1e9; I sfull=ii(-.5,.5); double Vmin=1e9;
    for(j=0;j<NCELL;j++){ I s=ii(-.5+j/16.0,-.5+(j+1)/16.0),e=epsI(s); I V=iadd(bv(&mu,s),imul(imul(e,ii(2*SINV,2*SINV)),bd(&mu,s))); I bi=bv(&b,s); if(FLT(6)&&is==18)V=ineg(V);
      if(!(V.m<0))vpos=0; if(!(V.h<0))vneg=0; if(!(bi.h<0))bneg=0; bmax=mx(bmax,bi.h); double lo=V.m<0?-V.m:(V.h<0?-V.h:0); if(lo<Vmin)Vmin=lo; }
    { I z=iball(0),e=epsI(z),m=bv(&mu,z),t=imul(e,imul(m,m)),bb=bv(&b,z),ka=iadd(m,ineg(imul(e,bb))),t2=imul(e,imul(ka,ka)); B g; for(j=0;j<=NS;j++)g.c[j]=GH[j]; g.r=TAU*T;
      I dv=bv(&d,z),gv=bv(&g,z),om=imul(iadd(ii(1,1),imul(e,gv)),iadd(ii(1,1),ineg(imul(e,dv))));
      printf("POINT %.10g gamma %a %a M2 %a %a Q2 %a %a om2 %a %a\n",e0,-gv.m,gv.h,-t.m/4,t.h/4,-t2.m/4,t2.h/4,-om.m,om.h); }
    /* V' = 3 mu_e + 2 eps mu_ee */
    { I e=epsI(sfull),D=iadd(imul(ii(3*SINV,3*SINV),bd(&mu,sfull)),imul(imul(e,ii(2*SINV*SINV,2*SINV*SINV)),bdd(&mu,sfull))); if(FLT(4))D=ineg(D); vdn=D.h<0; }
    int crit=!vpos&&!vneg;
    if(!bneg)all=0;
    if(crit){ ncrit++; if(!vdn)all=0; double lo=-.5,hi=.5; int q; I V;
      /* bisection for the sign change of V */
      for(q=0;q<60;q++){ double md=.5*(lo+hi); I s=ii(md,md); V=iadd(bv(&mu,s),imul(imul(epsI(s),ii(2*SINV,2*SINV)),bd(&mu,s))); if(V.m<0)lo=md; else if(V.h<0)hi=md; else break; }
      { double l=lo,h2=.5*(lo+hi); for(q=0;q<40;q++){ double md=.5*(l+h2); I s=ii(md,md); V=iadd(bv(&mu,s),imul(imul(epsI(s),ii(2*SINV,2*SINV)),bd(&mu,s))); if(V.m<0)l=md; else h2=md; } lo=l; if(FLT(5))lo=.5; }
      { double l=.5*(lo+hi),h2=hi; for(q=0;q<40;q++){ double md=.5*(l+h2); I s=ii(md,md); V=iadd(bv(&mu,s),imul(imul(epsI(s),ii(2*SINV,2*SINV)),bd(&mu,s))); if(V.h<0)h2=md; else l=md; } hi=h2; }
      { I s=ii(lo,hi),t; 
        I s1=ii(lo,lo),s2=ii(hi,hi),V1=iadd(bv(&mu,s1),imul(imul(epsI(s1),ii(128,128)),bd(&mu,s1))),V2=iadd(bv(&mu,s2),imul(imul(epsI(s2),ii(128,128)),bd(&mu,s2)));
        if(!(V1.m<0&&V2.h<0)){all=0;printf("bracket FAIL\n");}
        epsc=epsI(s); muc=bv(&mu,s); bc=bv(&b,s); t=imul(epsc,imul(muc,muc)); { I sm=ii(.5*(lo+hi),.5*(lo+hi)),mm=bv(&mu,sm),Vw=iadd(muc,imul(imul(epsc,ii(128,128)),bd(&mu,s))); t=imul(epsI(sm),imul(mm,mm)); Mmx2.m=t.m/4;
          Mmx2.h=t.h/4+(epsc.h+epsc.m)*muc.h*mx(Vw.m,Vw.h)/4; }
        /* omega^2=(1+eps g)(1-eps d) */
        { B g; for(j=0;j<=NS;j++)g.c[j]=GH[j]; g.r=TAU*T; I o1=iadd(ii(1,1),imul(epsc,bv(&g,s))),o2=iadd(ii(1,1),ineg(imul(epsc,bv(&d,s)))); omc=imul(o1,o2); } } }
    if(state==0&&(vneg||crit))state=1; else if(state==1&&vpos){all=0;printf("order FAIL\n");}
    if(crit&&ncrit>1)all=0;
    /* ---- profile: signs of p, y, and the Jacobian J ---- */
    int profok=1,Jok=1,Jz=0; double xp=0,xn1=0,xn2=0,xj1=0,xj2=0,Kmin=1e9;
    { int a,c; static I P[N+1],Mv[N+1],Mt[N+1],Pt[N+1],U[N+2],V[N+2],Jp[2*N+3],Yp[N+1],Dv[N+1]; B gb; for(k=0;k<=NS;k++)gb.c[k]=GH[k]; gb.r=TAU*T;
      for(c=0;c<NCELL;c++){ I s=ii(-.5+c/16.0,-.5+(c+1)/16.0),e=epsI(s),e2=imul(e,ii(2*SINV,2*SINV)),ga=bv(&gb,s);
        if(c==0&&is==0) e=ii(0,e.h),e2=ii(0,e2.h);
        /* origin z in [0,1/4] */
        for(k=0;k<=N;k++){ B cb=brv(&ZC[k],T),mb=brv(&ZM[k],T),ct=brt(&ZC[k],T),mt=brt(&ZM[k],T),yb=brv(&ZY[k],T); I cv=bv(&cb,s),mv=bv(&mb,s);
          P[k]=cv; Yp[k]=bv(&yb,s); Pt[k]=bv(&ct,s); Mt[k]=bv(&mt,s); if(k==0)Pt[0]=Mt[0]=iball(0); /* c_0=1/3, m_0=eps/3 do not depend on t */
          I kc=ii(3+2*k,3+2*k),kd=ii(4+2*k,4+2*k); U[k]=iadd(imul(kc,cv),imul(e2,bd(&cb,s))); V[k]=iadd(imul(kd,mv),imul(e2,bd(&mb,s))); }
        for(k=0;k<=2*N;k++){ I t=iball(0); for(a=0;a<=k;a++) if(a<=N&&k-a<=N) t=iadd(t,iadd(imul(U[a],Mt[k-a]),ineg(imul(Pt[a],V[k-a])))); Jp[k]=t; }
        /* Jp[1] = TAU*(eps/45)*z1 exactly >= 0 (Lemma); J/zeta = Jp[1] + zeta K must be > 0 for zeta > 0 */
        double c1=-(-TAU*Z1)*(1-0x1p-50); I lead=imul(imul(e,ii(c1,c1)),ii(-((-1.0)/45),1.0/45)); if(c==0&&is==0) lead=ii(0,lead.h);
        for(a=0;a<4;a++){ I x=ii(a/4.0,(a+1)/4.0),K=pev(Jp+2,2*N-2,x); I L=iadd(lead,imul(x,K)); if(FLT(8)){K=ineg(K);L=ineg(L);} if(!(K.m<0)&&!(L.m<0))Jok=0; double kk=-L.m; if(a&&kk<Kmin)Kmin=kk; if(!(pev(P,N,x).m<0)||!(pev(Yp,N,x).m<0))profok=0; }
        /* steps */
        int ph=0 /*y sign phase*/,pd=0,jp=0,jund=0; double xl;
        for(int st=0;st<nst;st++){ Step*q=&ST[st]; double hh=q->h; I ih=ii(-((-1)/hh),1/hh);
          { I o; o.m=(-1)/hh; o.h=1/hh; ih=o; }
          for(k=0;k<=N;k++){ B pb=brv(&q->u[PP][k],T),mb=brv(&q->u[MU][k],T),yb=brv(&q->u[YY][k],T),db=brv(&q->u[DD][k],T),pt=brt(&q->u[PP][k],T),mt=brt(&q->u[MU][k],T);
            P[k]=bv(&pb,s);Mv[k]=bv(&mb,s);Yp[k]=bv(&yb,s);Dv[k]=bv(&db,s);Pt[k]=bv(&pt,s);Mt[k]=bv(&mt,s);U[k]=imul(e2,bd(&pb,s));V[k]=iadd(Mv[k],imul(e2,bd(&mb,s))); }
          for(k=0;k<=N;k++){ /* x u' = (x0/h + xi) du/dxi */ I kk=ii(k,k),r=imul(ii(q->x0,q->x0),ih); I a1=imul(kk,P[k]),a2=imul(kk,Mv[k]); U[k]=iadd(U[k],a1); V[k]=iadd(V[k],a2); if(k){ U[k-1]=iadd(U[k-1],imul(r,a1)); V[k-1]=iadd(V[k-1],imul(r,a2)); } }
          for(k=0;k<=2*N;k++){ I t=iball(0); for(a=0;a<=k;a++) if(a<=N&&k-a<=N) t=iadd(t,iadd(imul(U[a],Mt[k-a]),ineg(imul(Pt[a],V[k-a])))); Jp[k]=t; }
          
          static I Jd[2*N+2],Yd[N+1]; for(k=1;k<=2*N;k++)Jd[k-1]=imul(ii(k,k),Jp[k]); for(k=1;k<=N;k++)Yd[k-1]=imul(ii(k,k),Yp[k]);
          for(a=0;a<4;a++){ I x=ii(a/4.0,(a+1)/4.0); xl=q->x0+(a+1)/4.0*hh; double xa=q->x0+a/4.0*hh;
            I pv=pev(P,N,x),yv=pev(Yp,N,x),jv=pev(Jp,2*N,x); if(FLT(7))yv=ineg(yv);
            /* qv encloses w = gamma - d (1 + eps gamma) + m/x = q/A on the whole subcell, from the verified solution
               coefficients of d and m (which carry the step remainder); A > 0, so w has the sign of q */
            I qv=iadd(iadd(ga,ineg(imul(pev(Dv,N,x),iadd(ii(1,1),imul(e,ga))))),imul(pev(Mv,N,x),ii(-((-1)/xl),1/xa)));
            /* y: + then one simple descending zero then - */
            if(ph==2&&!pd&&!(yv.h<0)) profok=0;
            if(ph==0){ if(!(yv.m<0)){ ph=1; if(xn1==0||xa<xn1)xn1=xa; } }
            if(ph==1){ if(yv.h<0){ ph=2; xn2=mx(xn2,xa);} else if(!(pev(Yd,N-1,x).h<0))profok=0; }
            /* p>0 certified until y<0 and q<0 give the maximum principle */
            if(!pd){ if(!(pv.m<0)) profok=0; if(ph==2&&qv.h<0&&xl>8){ pd=1; xp=mx(xp,xl);} } else if(!(qv.h<0)) profok=0;
            if(jp==0){ if(!(jv.m<0)){ jp=1; if(xj1==0||xa<xj1)xj1=xa; } }
            if(jp==1){ if(jv.h<0){ jp=2; xj2=mx(xj2,xa);} else if(!(pev(Jd,2*N-1,x).h<0)) jund=1; }
            else if(jp==2){ if(!(jv.h<0)) jund=1; } } }
        if(ph!=2||!pd)profok=0; if(jund||jp==1)Jok=0; if(c==0)Jz=jp; else if(Jz!=jp)Jok=0; } }
    Jz=Jz==2?1:0; if(FLT(10))Jz=!Jz;
    /* ---- tail of J ---- */
    int tok=0; double a1=0,a2=0;
    { B zt=brt(&u[PP],T),mt=brt(&u[MU],T),dt=brt(&u[DD],T),yt=brt(&u[YY],T); I s=sfull; I z=bv(&zt,s),yv=bv(&yt,s),mv=bv(&mt,s),dv=bv(&dt,s);
      /* zeta = -d_t(p/x) at X, zeta' = -(X^2 y_t - p_t/X)/X */
      double zlo=z.h<0?-(z.h)/1.0:0; double X=XEND; zlo=-(-zlo/X)*(1-0x1p-40); I zp=iadd(imul(ii(X*X,X*X),yv),imul(ineg(z),ii(1/X*(1-0x1p-40),1/X)));
      double en=tl.eps,R=tl.R,R1=tl.R1,R2=tl.R2,kp=tl.kp,A=tl.A,W=tl.W,EGn=nm(EG);
      if(zlo>0&&zp.h<0){ double m0=mx(mv.m,mv.h)/zlo*(FLT(9)?1e7:1),d0=mx(dv.m,dv.h)/zlo; a1=m0*1.05+1e-12; a2=d0*1.05+1e-12; int it; double gt=TAU*(1+en*(nm(u[DD])+tl.dd))/zlo; /* explicit d_t gamma term; zeta(x)>=zeta(X)>=zlo */
        for(it=0;it<200&&!tok;it++){ double dA=A*A*en*a1/X,dw=a2*EGn+a1/X+gt,dq=dA*tl.wn+A*dw,nn=1+en*(nm(u[MU])+tl.dmu)/X;
          double t1=en*dq*R*R/(2*kp)+2*(W+1)*R/kp+en*en*a1/X*R2*R2/(2*kp)+2*en*nn*R2*(1+1/(X*kp));
          double od=1+en*(nm(u[DD])+tl.dd);
          double t2=(2/X)*( en*a2*(A*W*R*R+en*R2*R2)/(2*kp) + od*( (dA*W+A*en*dq)*R*R/(2*kp) + 2*A*W*R/kp + 2*en*R2*(1+1/(X*kp)) ) );
          double n1=m0+t1,n2=d0+t2; if(n1<a1&&n2<a2){ double dG=a1/(X*X)+2*R/X,at=en*(dA*tl.G+A*dG),bt=at/X+2*A*dA*tl.wn+A*A*dw; tok=at*R1+bt*R<tl.bmin; break; }
          if(!(n1<a1))a1=1.05*n1; if(!(n2<a2))a2=1.05*n2; if(!(a1<1e6))break; }
        if(tok){ double emx=epsI(sfull).h,Ub=2*emx*SINV*1.5*R+X*R1+R; double nx=1+en*(nm(u[MU])+tl.dmu)/X,mp=((W+1)*R*R+en*nx*R2*R2),dV=2*emx*SINV*1.5*tl.dmu+tl.dmu+X*mp; double Vx=1e9;
          for(j=0;j<NCELL;j++){ I s1=ii(-.5+j/16.0,-.5+(j+1)/16.0); I V=iadd(bv(&muX,s1),imul(imul(epsI(s1),ii(2*SINV,2*SINV)),bd(&muX,s1))); double lo=V.m<0?-V.m:(V.h<0?-V.h:0); if(lo<Vx)Vx=lo; }
          tok=dV+Ub*a1<Vx; } } }
    int idx=-1; if(Jok&&tok&&!crit&&((vpos&&!Jz)||(vneg&&Jz))) idx=Jz;
    if(!profok)all=0; if(!crit&&idx<0)all=0;
    /* name each failed gate; a passing run prints none of these lines */
    if(!bneg)printf("GATE binding FAIL slab %d\n",is); if(crit&&!vdn)printf("GATE vprime FAIL slab %d\n",is);
    if(!profok)printf("GATE profile FAIL slab %d\n",is); if(!crit&&!Jok)printf("GATE jacobian FAIL slab %d\n",is);
    if(!crit&&!tok)printf("GATE jtail FAIL slab %d\n",is); if(!crit&&idx<0)printf("GATE index FAIL slab %d\n",is);
    if(crit&&ncrit>1)printf("GATE onecrit FAIL slab %d\n",is);
    /* endpoints outward: T, TU, rmu, bmax, a1, right ends up; Vmin, K, left ends down; mu0 is a centre, not a bound */
    printf("slab %2d eps[%.7f,%.7f] T %s TU %s mu0 %.7f rmu %s V%s Vmin %s Vd<0 %d bmax %s prof %d node[%s,%s] xp %s K %s Jok %d tok %d a1 %s z[%s,%s] INDEX %d\n",is,is*0x1p-6,(is+1)*0x1p-6,ex(T,1,3),ex(TU,1,3),mu.c[0],ex(mu.r,1,2),vpos?"+":vneg?"-":"0",DN(Vmin,4),vdn,UP(bmax,5),profok,DN(xn1,3),UP(xn2,3),UP(xp,2),ex(Kmin,-1,2),Jok,tok,ex(a1,1,2),DN(xj1,2),UP(xj2,2),idx);
    /* the uniqueness class of this slab: coefficients of the centre polynomial gamma-hat in s, half width, and tail constants */
    printf("GHAT %d",is); for(j=0;j<=NS;j++)printf(" %a",GH[j]);
    printf("\nCLASS %d halfwidth %a kprime %a R %a R1 %a dm %a dd %a\n",is,TAU*TU,tu.kp,tu.R,tu.R1,tu.dmu,tu.dd);
    fflush(stdout); }
  if(ncrit){ I f2=imul(epsc,imul(epsc,epsc));
#define PR(name,v,n) printf(name " in [%s,%s]\n  hex [%a,%a]\n",DN(-(v).m,n),UP((v).h,n),-(v).m,(v).h)
    PR("eps_c",epsc,12); PR("f0c^2",f2,12); PR("Mmax^2",Mmx2,11); PR("omega_c^2",omc,10); PR("mu_c",muc,9); PR("b_c",bc,10); }
  printf("ALL %s ncrit %d\n",all?"PASS":"FAIL",ncrit); return !all; }
