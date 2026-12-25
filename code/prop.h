/* prop.h: profile steps, linear columns, error propagation, Evans function. */
#ifndef PROP_H
#define PROP_H
#include "tm.h"
#define XT 9.0                    /* start of the tail                  */
#define XM 1.5                    /* matching point                     */
#define NL 16
#define NR 40
#define HL 0.09375
#define HR (-0.1875)
#define NS 4                      /* sub-steps for the logarithmic norm */
static int sab=0;                 /* sabotage selector, 0 = honest run  */

/* upper bound of exp */
static D uexp(D x){
  if(x>=0){ GATE(x<20,"exp-range"); D t=1,s=1; int k; for(k=1;k<80;k++){ t=t*x/k; s+=t; } return s+t; }
  D y=-x,t=1,s=-1; int k; for(k=1;k<80;k++){ t=lodiv(lomul(t,y),k); s=s-t; }      /* -s <= exp(y) */
  return 1/(-s); }
/* v <- exp(A) v + exp(A+) d for a matrix with nonnegative off-diagonal     */
static void expv(int n,D A[3][3],const D*v,D*o){
  D c=A[0][0]; for(int i=1;i<n;i++) c=mn(c,A[i][i]);
  D t[3],q[3],a=0; for(int i=0;i<n;i++){ D s=0; for(int j=0;j<n;j++) s+=i==j?A[i][i]-c:A[i][j]; a=mx(a,s); o[i]=t[i]=v[i]; }
  GATE(a<12,"exp-matrix");
  for(int k=1;k<=30;k++){ for(int i=0;i<n;i++){ q[i]=0; for(int j=0;j<n;j++) q[i]+=(i==j?A[i][i]-c:A[i][j])*t[j]; }
    for(int i=0;i<n;i++){ t[i]=q[i]/k; o[i]+=t[i]; } }
  D m=0; for(int i=0;i<n;i++) m=mx(m,t[i]); D e=uexp(c);
  for(int i=0;i<n;i++) o[i]=(o[i]+m)*e; }
static void advance(int n,D A[3][3],D*v,const D*d){ D a[3],b[3],P[3][3];
  expv(n,A,v,a); for(int i=0;i<n;i++)for(int j=0;j<n;j++) P[i][j]=mx(A[i][j],0);
  expv(n,P,d,b); for(int i=0;i<n;i++) v[i]=a[i]+b[i]; }

/* complex balls with real centre, and general ones */
typedef struct { D c,r; } B;
typedef struct { D x,y,r; } CB;
static B bI(I z,D r){ B b; b.c=mid(z); b.r=rad(z,b.c)+r; return b; }
static B bmul(B a,B b){ return bI(mul(pt(a.c),pt(b.c)),ab(a.c)*b.r+ab(b.c)*a.r+a.r*b.r); }
static B badd(B a,B b){ return bI(add(pt(a.c),pt(b.c)),a.r+b.r); }
static B bneg(B a){ B b={-a.c,a.r}; return b; }
static B bnum(D a){ B b={a,0}; return b; }
static D bmag(B a){ return ab(a.c)+a.r; }
static CB ccb(CB a,B s){ CB z; I u=add(pt(a.x),pt(s.c)); z.x=mid(u); z.y=a.y; z.r=a.r+s.r+rad(u,z.x); return z; }
static CB cneg(CB a){ CB z={-a.x,-a.y,a.r}; return z; }
static D cup(CB a){ return hyp(a.x,a.y)+a.r; }
static D clow(CB a){ D m=mx(ab(a.x),ab(a.y)),x2=lomul(a.x,a.x)-0,y2=lomul(a.y,a.y); /* lower sqrt */
  D s=-((-x2)-y2); (void)m; if(!(s>0)) return -a.r; D u=usqrt(s); D l=lodiv(s,u); return losub(l,a.r); }
static CB cball(const C2*z){ CB b; b.x=z->a[0][0][0]; b.y=z->a[1][0][0]; b.r=z->r;
  for(int i=0;i<S1;i++)for(int j=0;j<S2;j++) if(i||j) b.r+=hyp(z->a[0][i][j],z->a[1][i][j]);
  return b; }

/* one x-step: x = x0 + h s, 0<=s<=1 */
typedef struct { D x0,h; T V,U,P1,P2,Q1,Q2,Q3,xP2,xQ1,xQ3; B v[NS],u[NS]; } Step;
static Step SL[NL],SR[NR];
static D ec,eh;                   /* epsilon = ec + eh sigma1           */
static B eb(void){ B b={ec,eh}; return b; }

/* logarithmic norm of [[j11, j12],[j21, -j11 (-2/x)]] in |(w c, d)| */
static D lognorm(B j11,CB j12,CB j21,D w,int in,D xlo){
  I re=mul(pt(0.5),add(mul(pt(w),pt(j12.x)),neg(ball(0,0)))),im=mul(pt(0.5),mul(pt(w),pt(j12.y)));
  I qx={(-j21.x)/w,j21.x/w},qy={(-j21.y)/w,j21.y/w};
  re=add(re,mul(pt(0.5),qx)); im=add(im,neg(mul(pt(0.5),qy)));
  D m=hyp(mag(re),mag(im))+0.5*(w*j12.r+j21.r/w);
  D a=(in?-j11.c:j11.c)+j11.r,d=(in?j11.c:-j11.c)+j11.r; if(in) d+=2/xlo;
  D df=0.5*mx(a-d,d-a); return 0.5*(a+d)+hyp(df,m); }
static D wopt(CB j12,CB j21){ D w=usqrt(hyp(j21.x,j21.y)/(hyp(j12.x,j12.y)+1e-9)); return mn(mx(w,1),16); }

/* ---- profile ------------------------------------------------------------ */
static void ts_mulcoef(D a[][S1],D b[][S1],int m,D*o){ /* order m in s of a*b, plain doubles */
  for(int i=0;i<S1;i++) o[i]=0;
  for(int k=0;k<=m;k++)for(int i=0;i<S1;i++)for(int j=0;i+j<S1;j++) o[i+j]+=a[k][i]*b[m-k][j]; }
static void e1(const D*a,D*o){ for(int i=S1-1;i>=0;i--) o[i]=ec*a[i]+(i?eh*a[i-1]:0); }
/* approximate Taylor coefficients (no claim attached to them) */
static void pguess(Step*st,const D*v0,const D*u0,int first){
  D (*V)[S1]=st->V.c,(*U)[S1]=st->U.c; D t[M+1][S1],et[M+1][S1],x0=st->x0,h=st->h;
  memset(&st->V,0,sizeof(T)); memset(&st->U,0,sizeof(T));
  memcpy(V[0],v0,sizeof(D)*S1); if(!first) memcpy(U[0],u0,sizeof(D)*S1);
  D r2p[S1]={0};
  for(int m=0;m<M;m++){ D a[S1],b[S1],eb1[S1],r1[S1],r2[S1];
    ts_mulcoef(V,V,m,a); ts_mulcoef(U,U,m,b); e1(b,eb1); for(int i=0;i<S1;i++) t[m][i]=a[i]-eb1[i]; e1(t[m],et[m]);
    ts_mulcoef(et,U,m,a); ts_mulcoef(t,V,m,b);
    for(int i=0;i<S1;i++){ r1[i]=-U[m][i]+a[i]; r2[i]=-V[m][i]+b[i];
      if(sab==1&&m==3) r1[i]*=1.0009765625;
      V[m+1][i]=h*r1[i]/(m+1);
      U[m+1][i]= first? h*r2[i]/(m+3) : h/(x0*(m+1))*(x0*r2[i]+h*r2p[i]-(m+2)*U[m][i]); r2p[i]=r2[i]; } } }
static void tx(const T*a,D x0,D h,T*o){ /* (x0+h s) a */ D r=(ab(x0)+ab(h))*a->r; T q;
  for(int m=0;m<=M;m++)for(int i=0;i<S1;i++){ I z=mul(pt(x0),pt(a->c[m][i])); if(m) z=add(z,mul(pt(h),pt(a->c[m-1][i]))); D v=mid(z); r+=rad(z,v); q.c[m][i]=v; }
  for(int i=0;i<S1;i++) r+=ab(h)*ab(a->c[M][i]);
  q.r=r; *o=q; }
static void tconst(T*a,D c){ memset(a,0,sizeof(T)); a->c[0][0]=c; }
/* t = V^2 - eps U^2, P1 = 1-eps t, P2 = 1-t, and the products */
static void coeffs(Step*st){ T vv,uu,uv,eu,t,et,one; tconst(&one,1);
  tmul(&st->V,&st->V,&vv); tmul(&st->U,&st->U,&uu); tmul(&st->U,&st->V,&uv);
  teps(ec,eh,&uu,&eu); taxpy(&vv,-1,&eu,&t); teps(ec,eh,&t,&et);
  taxpy(&one,-1,&et,&st->P1); taxpy(&one,-1,&t,&st->P2); st->Q3=vv; teps(ec,eh,&uv,&st->Q1); teps(ec,eh,&eu,&st->Q2);
  tx(&st->P2,st->x0,st->h,&st->xP2); tx(&st->Q1,st->x0,st->h,&st->xQ1); tx(&st->Q3,st->x0,st->h,&st->xQ3); }
static D xlow(const Step*st){ return st->h>0?st->x0:-((-st->x0)-st->h); }
/* defect of the polynomial pair in dV/ds = h RHS1, dU/ds = h RHS2 */
static void pdefect(Step*st,int first,D*dv,D*du){ T a; D h=st->h,x0=st->x0,s=0;
  st->V.r=st->U.r=0; coeffs(st); tmul(&st->P1,&st->U,&a);
  for(int m=0;m<=M;m++)for(int i=0;i<S1;i++){ I z=mul(pt(h),pt(a.c[m][i])); if(m<M) z=add(z,mul(pt(m+1),pt(st->V.c[m+1][i]))); s+=mag(z); }
  *dv=s+ab(h)*a.r; s=0;
  tmul(first?&st->P2:&st->xP2,&st->V,&a);
  for(int m=0;m<=M;m++)for(int i=0;i<S1;i++){ I z=mul(pt(h),pt(a.c[m][i]));
    if(first){ if(m<M) z=add(z,mul(pt(m+3),pt(st->U.c[m+1][i]))); }
    else { if(m<M) z=add(z,mul(mul(pt(x0),pt(m+1)),pt(st->U.c[m+1][i]))); z=add(z,mul(mul(pt(h),pt(m+2)),pt(st->U.c[m][i]))); }
    s+=mag(z); }
  s+=ab(h)*a.r; *du=first?s:s/xlow(st); if(first) for(int i=0;i<S1;i++) GATE(st->U.c[0][i]==0,"origin"); }
/* run a chain; e0 = componentwise error of the starting data; returns end error */
static void profile(Step*S,int ns,D x0,D h,const D*v0,const D*u0,D ev,D eu,D*ov,D*ou,D*rv,D*ru){
  D v[S1],u[S1],w=1,n; memcpy(v,v0,sizeof v); memcpy(u,u0,sizeof u); n=hyp(ev,eu); int out=h>0;
  for(int k=0;k<ns;k++){ Step*st=S+k; st->x0=x0+k*h; st->h=h; int first=out&&k==0; D dv,du;
    pguess(st,v,u,first); pdefect(st,first,&dv,&du);
    /* a priori tube radii Rv, Ru, verified a posteriori; retried when too small */
    D n0=n,w0=w,Rv=2*n/w+2*(dv+du)+1e-300,Ru=2*n+2*(dv+du)+1e-300,xl=xlow(st),sv=0,su=0;
    for(int it=0;;it++){ n=n0; w=w0; sv=n/w; su=n;
      for(int q=0;q<NS;q++){ D s0=(D)q/NS,s1=(D)(q+1)/NS,c,r; B V,U;
        trange(&st->V,s0,s1,1,&c,&r); V.c=c; V.r=r; trange(&st->U,s0,s1,1,&c,&r); U.c=c; U.r=r;
        st->v[q]=V; st->u[q]=U; V.r+=Rv; U.r+=Ru; B e=eb();
        B vv=bmul(V,V),uu=bmul(e,bmul(U,U)),t=badd(vv,bneg(uu)),q1=bmul(e,bmul(U,V)),q2=bmul(e,uu);
        B j11=badd(q1,q1),j12=badd(badd(bnum(-1),bmul(e,t)),bneg(badd(q2,q2))),j21=badd(badd(bnum(-1),t),badd(vv,vv));
        CB a={j12.c,0,j12.r},b={j21.c,0,j21.r}; D w2=wopt(a,b); n=n*mx(1,w2/w); w=w2;
        D mu=lognorm(j11,a,b,w,!out,xl)*(ab(h)/NS); D g=uexp(mu),gp=uexp(mx(mu,0));
        D dd=gp*hyp(w*dv,du)/NS,top=mx(1,g)*n+dd; sv=mx(sv,top/w); su=mx(su,top); n=g*n+dd; }
      if(sv<Rv&&su<Ru) break;
      GATE(it<8&&sv<1&&su<1,"tube"); Rv=1.5*sv; Ru=1.5*su; }
    st->V.r=st->U.r=0; D ra=0,rb=0;
    for(int i=0;i<S1;i++){ I a=pt(0),b=pt(0); for(int m=0;m<=M;m++){ a=add(a,pt(st->V.c[m][i])); b=add(b,pt(st->U.c[m][i])); }
      v[i]=mid(a); u[i]=mid(b); ra+=rad(a,v[i]); rb+=rad(b,u[i]); }
    st->V.r=sv; st->U.r=su; for(int q=0;q<NS;q++){ st->v[q].r+=sv; st->u[q].r+=su; }
    coeffs(st); n+=hyp(w*ra,rb); }
  memcpy(ov,v,sizeof v); memcpy(ou,u,sizeof u); *rv=n/w; *ru=n; }

/* ---- linear columns ------------------------------------------------------ */
typedef struct { C2 E,kg,kf,ag,af,eE; CB bE,bkg,bkf,bag,baf; } EV;
typedef struct { C2 y[4]; D r[4]; } Col;             /* c_f,d_f,c_g,d_g */
static D Y[4][M+2][2][S1][S2],RS[2][M+1][2][S1][S2];
static D ysuf[4][M+1][S1+1],rsuf[2][M+1][S1+1];
static D l1suf(D y[2][S1][S2],D*suf){ suf[S1]=0; for(int p=S1-1;p>=0;p--){ D s=suf[p+1]; for(int q=0;q<2;q++)for(int j=0;j<S2;j++) s+=ab(y[q][p][j]); suf[p]=s; } return suf[0]; }
static D tacc(const T*K,D y[][2][S1][S2],D suf[][S1+1],int m,int sg,D H[2][S1][S2],D N[2][S1][S2]){ D r=0;
  for(int k=0;k<=m;k++) for(int i=0;i<S1;i++){ D x=K->c[k][i]; if(x==0) continue; if(sg<0) x=-x; D n=-x; D (*z)[S1][S2]=y[m-k];
    if(i) r+=ab(x)*suf[m-k][S1-i];
    for(int q=0;q<2;q++){ const D*a=z[q][0]; D*hh=H[q][i],*nn=N[q][i]; int L=(S1-i)*S2; for(int j=0;j<L;j++){ hh[j]+=x*a[j]; nn[j]+=n*a[j]; } } }
  return r; }
/* bound of the orders above M in s, and of the remainder of K */
static D thigh(const T*K,D suf[][S1+1]){ D r=0,tot=0,kn[M+1],acc=0; int k;
  for(k=0;k<=M;k++){ kn[k]=0; for(int i=0;i<S1;i++) kn[k]+=ab(K->c[k][i]); tot+=suf[k][0]; }
  for(k=1;k<=M;k++){ acc+=suf[M+1-k][0]; r+=kn[k]*acc; }
  return r+K->r*tot; }
static void cscal(const C2*a,D f,C2*o){ C2 t; D r=ab(f)*a->r; for(int q=0;q<2;q++)for(int i=0;i<S1;i++)for(int j=0;j<S2;j++){ I z=mul(pt(f),pt(a->a[q][i][j])); D v=mid(z); r+=rad(z,v); t.a[q][i][j]=v; } t.r=r; *o=t; }

typedef struct { D k,km,re,rel,a,am; } FB;            /* bounds for the f block */
static FB fbounds(const EV*ev){ FB f; f.k=cup(ev->bkf); f.km=clow(ev->bkf); f.re=ev->bkf.x+ev->bkf.r; f.rel=losub(ev->bkf.x,ev->bkf.r);
  f.a=cup(ev->baf); f.am=clow(ev->baf); GATE(f.km>0&&f.am>0&&f.rel>0,"f-block"); return f; }
/* |P|,|M| <= (|k|x+1)|c| + |a|x|d| */
static D toPM(const FB*f,D x,D c,D d){ return (f->k*x+1)*c+f->a*x*d; }

/* Integrate one column.  n: left = weighted norms (f,g); right = (|P|,|M|,g). */
static void column(Step*S,int ns,const EV*ev,Col*C,D*n,D*wg){
  int out=S[0].h>0; D w[2]={wg[0],wg[1]}; FB f; if(!out) f=fbounds(ev);
  for(int st_=0;st_<ns;st_++){ Step*st=S+st_; int first=out&&st_==0; D h=st->h,x0=st->x0,hh=ab(h);
    D dc[2]={0,0},dd[2]={0,0},er[2]={0,0}; C2 Ex,Eh; cscal(&ev->E,x0,&Ex); cscal(&ev->E,h,&Eh);
    const T*P2=first?&st->P2:&st->xP2,*q1=first?&st->Q1:&st->xQ1,*q3=first?&st->Q3:&st->xQ3;
    memset(Y,0,sizeof Y); for(int c=0;c<4;c++) memcpy(Y[c][0],C->y[c].a,sizeof Y[c][0]);
    for(int m=0;m<=M;m++){
      for(int c=0;c<4;c++) l1suf(Y[c][m],ysuf[c][m]);
      for(int e=0;e<2;e++){ for(int q=0;q<2;q++)for(int i=0;i<S1;i++)for(int j=0;j<S2;j++){ I z=add(pt(Y[e][m][q][i][j]),pt(Y[2+e][m][q][i][j])); D v=mid(z); RS[e][m][q][i][j]=v; er[e]+=rad(z,v); } l1suf(RS[e][m],rsuf[e][m]); }
      D H1[2][S1][S2],N1_[2][S1][S2],H2[2][S1][S2],N2_[2][S1][S2]; memset(H1,0,sizeof H1); memset(N1_,0,sizeof H1); memset(H2,0,sizeof H1); memset(N2_,0,sizeof H1);
      D r1=tacc(&st->Q1,RS[0],rsuf[0],m,1,H1,N1_); r1+=tacc(&st->Q2,RS[1],rsuf[1],m,-1,H1,N1_);
      D r2=tacc(q3,RS[0],rsuf[0],m,1,H2,N2_); r2+=tacc(q1,RS[1],rsuf[1],m,-1,H2,N2_);
      for(int b=0;b<2;b++){ int s=b?1:-1; D H[2][S1][S2],N[2][S1][S2],r;    /* E_f=-E, E_g=E */
        memcpy(H,H1,sizeof H); memcpy(N,N1_,sizeof H); r=r1+tacc(&st->P1,Y[2*b+1],ysuf[2*b+1],m,-1,H,N);
        r+=cacc(&ev->eE,Y[2*b+1][m],(sab==2)?s:-s,H,N); dc[b]+=hh*r;
        for(int q=0;q<2;q++)for(int i=0;i<S1;i++)for(int j=0;j<S2;j++){ I z={N[q][i][j],H[q][i][j]}; z=mul(pt(h),z); D v=0; if(m<M){ v=mid(z)/(m+1); Y[2*b][m+1][q][i][j]=v; }
          dc[b]+=mag(sub(z,mul(pt(m+1),pt(v)))); }
        memcpy(H,H2,sizeof H); memcpy(N,N2_,sizeof H); r=r2+tacc(P2,Y[2*b],ysuf[2*b],m,-1,H,N);
        if(first) r+=cacc(&ev->E,Y[2*b][m],s,H,N);
        else { r+=cacc(&Ex,Y[2*b][m],s,H,N); if(m) r+=cacc(&Eh,Y[2*b][m-1],s,H,N); }
        dd[b]+=hh*r;
        for(int q=0;q<2;q++)for(int i=0;i<S1;i++)for(int j=0;j<S2;j++){ I z={N[q][i][j],H[q][i][j]}; z=mul(pt(h),z); D v=0;
          if(first){ if(m<M){ v=mid(z)/(m+3); Y[2*b+1][m+1][q][i][j]=v; } dd[b]+=mag(sub(z,mul(pt(m+3),pt(v)))); }
          else { z=sub(z,mul(mul(pt(h),pt(m+2)),pt(Y[2*b+1][m][q][i][j]))); if(m<M){ v=mid(z)/(x0*(m+1)); Y[2*b+1][m+1][q][i][j]=v; }
            dd[b]+=mag(sub(z,mul(mul(pt(x0),pt(m+1)),pt(v)))); } } } }
    { D g1=thigh(&st->Q1,rsuf[0])+thigh(&st->Q2,rsuf[1])+(tnorm(&st->Q1)+st->Q1.r)*er[0]+(tnorm(&st->Q2)+st->Q2.r)*er[1];
      D g2=thigh(q3,rsuf[0])+thigh(q1,rsuf[1])+(tnorm(q3)+q3->r)*er[0]+(tnorm(q1)+q1->r)*er[1];
      for(int b=0;b<2;b++){ D yc=0,yd=0; for(int m=0;m<=M;m++){ yc+=ysuf[2*b][m][0]; yd+=ysuf[2*b+1][m][0]; }
        dc[b]+=hh*(g1+thigh(&st->P1,ysuf[2*b+1])+ev->eE.r*yd);
        dd[b]+=hh*(g2+thigh(P2,ysuf[2*b])+(first?ev->E.r*yc:(Ex.r+Eh.r)*yc+cnorm(&Eh)*ysuf[2*b][M][0]));
        if(!first) dd[b]=dd[b]/xlow(st); } }
    D xl=xlow(st),xh=h>0?st->x0+h:st->x0;
    for(int qq=0;qq<NS;qq++){ int q=qq; B V=st->v[q],U=st->u[q],e=eb(); D f0=hh/NS;
      B vv=bmul(V,V),uu=bmul(e,bmul(U,U)),t=badd(vv,bneg(uu)),Q1=bmul(e,bmul(U,V)),Q2=bmul(e,uu),et=bmul(e,t);
      D A[3][3]={{0}},d[3]; D mu[2],w2[2];
      for(int b=out?0:1;b<2;b++){ CB E=b?ev->bE:cneg(ev->bE),eE=b?ev->bag:ev->baf; /* 1+eps E_j */
        CB j12=cneg(ccb(eE,badd(bneg(et),Q2))),j21=ccb(E,badd(badd(bnum(-1),t),vv));
        w2[b]=wopt(j12,j21); mu[b]=lognorm(Q1,j12,j21,w2[b],!out,xl);
        D g=mx(1,w2[b]/w[b]); n[out?b:2]=n[out?b:2]*g; w[b]=w2[b]; }
      D m1=bmag(Q1),m2=bmag(Q2),m3=bmag(vv);
      if(out){ for(int b=0;b<2;b++){ int o=1-b; A[b][b]=mu[b]*f0;
          A[b][o]=f0*hyp(hyp(m1*w[b]/w[o],m2*w[b]),hyp(m3/w[o],m1)); d[b]=hyp(w[b]*dc[b],dd[b])/NS; }
        advance(2,A,n,d); }
      else { D kxl=lomul(f.km,xl),axl=lomul(f.am,xl),cf=1/(2*kxl),df=(1+1/kxl)/(2*axl);          /* |c_f|<=cf(P+M), |d_f|<=df(P+M) */
        D metd=bmag(badd(et,bneg(Q2))),mt3=bmag(badd(t,vv));
        D rc=m1*cf+metd*df,rd=mt3*cf+m1*df,p=toPM(&f,xh,rc,rd);
        D gc=m1/w[1]+m2,gd=m3/w[1]+m1,pg=toPM(&f,xh,gc,gd);
        A[0][0]=f0*(f.re+p); A[0][1]=f0*p; A[0][2]=f0*pg; A[1][0]=f0*p; A[1][1]=f0*(-f.rel+p); A[1][2]=f0*pg;
        A[2][0]=A[2][1]=f0*hyp(w[1]*(m1*cf+m2*df),m3*cf+m1*df); A[2][2]=f0*mu[1];
        d[0]=d[1]=toPM(&f,xh,dc[0],dd[0])/NS; d[2]=hyp(w[1]*dc[1],dd[1])/NS;
        advance(3,A,n,d); } }
    D rr[4]; for(int c=0;c<4;c++){ rr[c]=0; for(int q=0;q<2;q++)for(int i=0;i<S1;i++)for(int j=0;j<S2;j++){ I a=pt(0); for(int m=0;m<=M;m++) a=add(a,pt(Y[c][m][q][i][j])); D v=mid(a); C->y[c].a[q][i][j]=v; rr[c]+=rad(a,v); } }
    D xe=h>0?xh:xl;
    if(out){ n[0]+=hyp(w[0]*rr[0],rr[1]); n[1]+=hyp(w[1]*rr[2],rr[3]); }
    else { D p=toPM(&f,xe,rr[0],rr[1]); n[0]+=p; n[1]+=p; n[2]+=hyp(w[1]*rr[2],rr[3]); } }
  if(out){ C->y[0].r=n[0]/w[0]; C->y[1].r=n[0]; C->y[2].r=n[1]/w[1]; C->y[3].r=n[1]; }
  else { D s=n[0]+n[1],kxm=lomul(f.km,XM),axm=lomul(f.am,XM); C->y[0].r=s/(2*kxm); C->y[1].r=s*(1+1/kxm)/(2*axm); C->y[2].r=n[2]/w[1]; C->y[3].r=n[2]; }
  wg[0]=w[0]; wg[1]=w[1]; }
#endif
