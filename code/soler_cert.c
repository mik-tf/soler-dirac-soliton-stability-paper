/* soler_cert.c: certified ground-state branch of the 3D cubic Soler model,
 * charge turning point, and radial spectral count.
 *   soler_cert profile [first last]     branch, charge, energy, glue
 *   soler_cert evans  cell [only first last] winding numbers for one eps-cell
 *   soler_cert sign0                    sign of the Evans function at eps=0
 *   soler_cert points                   enclosures for the mpmath cross-check
 * An optional leading argument -sK plants fault K:
 *    1 wrong profile recurrence          2 wrong sign of the eps E term
 *    3 A times 1+2^-16, ball kept         4 energy supremum times 1.25
 *    5 glue shifted by 1e-6              6 sign of the charge derivative
 *    7 kappa_g on the wrong sheet        8 sign of one Laplace minor
 *    9 one contour cell reversed        10 round to nearest
 *   11 sign flipped in sign0           12 kappa_g on the wrong sheet, before
 *                                         the branch test
 * Fault 2 is a consistent wrong equation: only mpcheck.py can see it.
 * Internal tests of the determinant: F(0)=0 (trivial-zero) and agreement of
 * neighbouring contour cells at their common node (node-match).
 * Printed decimals: lower bounds are rounded down, upper bounds and radii up,
 * and eps-cells are exact.  points prints hexadecimal numbers (exact), and the
 * lines written with VERB are diagnostics without a claim.
 * A failed test prints GATE FAIL <name> and exits with status 2.
 * With VERB set in the environment evans prints one line per contour cell.
 * Restricting evans to part of a path (only first last) skips the count.   */
#include "prop.h"
#include "cells.h"

typedef struct { D A[S1],B[S1],rA,rB,p[S1],eta; } Sol;
static Sol so;

/* ---- decimal output ------------------------------------------------------
 * dec(x,p,up,st) writes x with p significant digits, rounded up (up=1) or down
 * (up=0).  1100 digits hold every double exactly, so the expansion by snprintf
 * is exact in every rounding mode; the digits beyond p are cut here.
 * Style 'e' is d.dde-dd, style 'g' a fixed-point number without final zeros. */
static const char*dec(D x,int p,int up,char st){ static char ring[16][96]; static int at_; char*o=ring[at_++&15]; static char b[1200];
  if(x!=x||x-x!=0) fail("print"); if(x==0) return "0";
  snprintf(b,sizeof b,"%.1100e",ab(x)); int e=atoi(strchr(b,'e')+1),tail=0; char d[72]; GATE(p>0&&p<64,"print");
  for(int i=0;i<1101;i++){ char c=b[i?i+1:0]; if(i<p) d[i]=c; else if(c!='0') tail=1; }
  if(tail&&(up?x>0:x<0)){ int i=p-1; while(i>=0&&d[i]=='9') d[i--]='0'; if(i>=0) d[i]++; else { d[0]='1'; e++; } }
  char*q=o; if(x<0) *q++='-';
  if(st=='e'){ *q++=d[0]; if(p>1) *q++='.'; for(int i=1;i<p;i++) *q++=d[i]; snprintf(q,16,"e%c%02d",e<0?'-':'+',e<0?-e:e); return o; }
  GATE(e>-10&&e<p,"print"); while(p>e+1&&p>1&&d[p-1]=='0')
    p--;
  if(e<0){ *q++='0'; *q++='.'; for(int i=-1;i>e;i--) *q++='0'; for(int i=0;i<p;i++) *q++=d[i]; }
  else for(int i=0;i<p;i++){ *q++=d[i]; if(i==e&&i+1<p) *q++='.'; }
  *q=0; return o; }
#define EXACT(x) dec(x,60,1,'g')     /* cell centres and half-widths are dyadic */

/* ---- approximate solution (no claim) ------------------------------------ */
static void march(Step*S,int ns,D x0,D h,const D*v0,const D*u0,D*v,D*u){
  D a[S1],b[S1]; memcpy(a,v0,sizeof a); memcpy(b,u0,sizeof b);
  for(int k=0;k<ns;k++){ S->x0=x0+k*h; S->h=h; pguess(S,a,b,h>0&&k==0);
    for(int i=0;i<S1;i++){ D s=0,t=0; for(int m=M;m>=0;m--){ s+=S->V.c[m][i]; t+=S->U.c[m][i]; } a[i]=s; b[i]=t; } }
  memcpy(v,a,sizeof a); memcpy(u,b,sizeof b); }
static void resid(const D*A,const D*B,D*f,D*g){ static Step w; D z[S1]={0},b1[S1],v[S1],u[S1],p[S1],q[S1];
  for(int i=0;i<S1;i++) b1[i]=B[i]*(1+1/XT);
  march(&w,NL,0,HL,A,z,v,u); march(&w,NR,XT,HR,B,b1,p,q);
  for(int i=0;i<S1;i++){ f[i]=v[i]-p[i]; g[i]=u[i]-q[i]; } }
static D Mi[2][2];
static void newton(Sol*s){ D e=ec,ee=eh; memset(s,0,sizeof *s); int n=sizeof tabE/sizeof tabE[0],k=0; while(k<n-2&&tabE[k+1]<ec) k++;
  D t=(ec-tabE[k])/(tabE[k+1]-tabE[k]); s->A[0]=tabA[k]+t*(tabA[k+1]-tabA[k]); s->B[0]=tabB[k]+t*(tabB[k+1]-tabB[k]);
  eh=0; D f[S1],g[S1],f1[S1],g1[S1],J[2][2];
  for(int it=0;it<8;it++){ resid(s->A,s->B,f,g); D c=s->A[0],d=1e-6; s->A[0]=c+d; resid(s->A,s->B,f1,g1); J[0][0]=(f1[0]-f[0])/d; J[1][0]=(g1[0]-g[0])/d; s->A[0]=c;
    c=s->B[0]; d=1e-6*c; s->B[0]=c+d; resid(s->A,s->B,f1,g1); J[0][1]=(f1[0]-f[0])/d; J[1][1]=(g1[0]-g[0])/d; s->B[0]=c;
    D q=J[0][0]*J[1][1]-J[0][1]*J[1][0]; Mi[0][0]=J[1][1]/q; Mi[0][1]=-J[0][1]/q; Mi[1][0]=-J[1][0]/q; Mi[1][1]=J[0][0]/q;
    s->A[0]-=Mi[0][0]*f[0]+Mi[0][1]*g[0]; s->B[0]-=Mi[1][0]*f[0]+Mi[1][1]*g[0]; }
  ec=e; eh=ee;
  for(int it=0;it<14;it++){ resid(s->A,s->B,f,g); for(int i=0;i<S1;i++){ s->A[i]-=Mi[0][0]*f[i]+Mi[0][1]*g[i]; s->B[i]-=Mi[1][0]*f[i]+Mi[1][1]*g[i]; } } }

/* ---- helper models ------------------------------------------------------ */
static void cset(C2*z,D x,D y){ czero(z); z->a[0][0][0]=x; z->a[1][0][0]=y; }
static void ceps(C2*z){ czero(z); z->a[0][0][0]=ec; z->a[0][1][0]=eh; }
static void balls(EV*e){ e->bE=cball(&e->E); e->bkg=cball(&e->kg); e->bkf=cball(&e->kf); e->bag=cball(&e->ag); e->baf=cball(&e->af); }
static D chypr(const C2*z){ CB b=cball(z); return cup(b); }

/* ---- Krawczyk operator for the matching problem ------------------------- */
static void solve(int cell,int show){ Sol*s=&so; newton(s);
  D z[S1]={0},b1[S1],v[S1],u[S1],p[S1],q[S1],rv,ru,rp,rq,nB=0; for(int i=0;i<S1;i++){ b1[i]=s->B[i]*(1+1/XT); nB+=ab(s->B[i]); }
  D zz=2.1*nB*nB*nB+1e-15*nB; GATE(nB<0.01,"tail-size");
  /* residual at the centre and radii of the ball; one pass. Fault 3 moves the
   * centre after the ball is fixed and evaluates the residual a second time. */
  D r0[2],r[2]; for(int pass=0;;pass++){
  profile(SL,NL,0,HL,s->A,z,0,0,v,u,&rv,&ru); profile(SR,NR,XT,HR,s->B,b1,zz,zz,p,q,&rp,&rq);
  D f=rv+rp,g=ru+rq; for(int i=0;i<S1;i++){ f+=mag(sub(pt(v[i]),pt(p[i]))); g+=mag(sub(pt(u[i]),pt(q[i]))); }
  for(int i=0;i<2;i++){ r0[i]=ab(Mi[i][0])*f+ab(Mi[i][1])*g; if(!pass) r[i]=4*r0[i]; }
  if(sab!=3||pass) break;
  s->A[0]*=1.0000152587890625; }
  D rb=1.5*r[1]+zz; GATE(nB+r[1]<0.01,"tail-size");
  profile(SL,NL,0,HL,s->A,z,r[0],0,v,u,&rv,&ru); profile(SR,NR,XT,HR,s->B,b1,rb,rb,p,q,&rp,&rq);
  static EV e; memset(&e,0,sizeof e); cset(&e.kg,1,0); cset(&e.kf,1,0); cset(&e.ag,1,0); cset(&e.af,1,0); balls(&e);
  static Col a,b; memset(&a,0,sizeof a); memset(&b,0,sizeof b); D n[3]={0,0,0},wg[2]={1,1};
  a.y[0].a[0][0][0]=a.y[2].a[0][0][0]=1; column(SL,NL,&e,&a,n,wg);
  b.y[0].a[0][0][0]=b.y[2].a[0][0][0]=1; b.y[1].a[0][0][0]=b.y[3].a[0][0][0]=1+1/XT;
  { FB fb=fbounds(&e); D t=6.1*(nB+r[1])*(nB+r[1])+1e-15; n[0]=n[1]=toPM(&fb,XT,t,t); n[2]=1.5*t; wg[0]=wg[1]=1; }
  column(SR,NR,&e,&b,n,wg);
  /* DF = [dA yL, -dB yR]; rows: V = (c_f+c_g)/2 and U = (d_f+d_g)/2 (equal here) */
  D DF[2][2][S1],dr[2][2]; for(int k=0;k<2;k++){ for(int i=0;i<S1;i++){ DF[k][0][i]=a.y[k].a[0][i][0]; DF[k][1][i]=-b.y[k].a[0][i][0]; }
    dr[k][0]=a.y[k].r; dr[k][1]=b.y[k].r; }
  D qm=0; for(int i=0;i<2;i++){ D tot=r0[i]; for(int j=0;j<2;j++){ D w=0; for(int l=0;l<S1;l++){ I t=pt(i==j&&l==0?1:0); for(int k=0;k<2;k++) t=sub(t,mul(pt(Mi[i][k]),pt(DF[k][j][l])));
        w+=mag(t); }
      for(int k=0;k<2;k++) w+=ab(Mi[i][k])*dr[k][j];
      tot+=w*r[j]; qm=mx(qm,w*r[j]/r[i]); }
    GATE(tot<=0.75*r[i],"krawczyk"); }
  s->rA=r[0]; s->rB=r[1];
  /* N = int (V^2+eps U^2) x^2 dx */
  I acc[S1]; for(int i=0;i<S1;i++) acc[i]=pt(0); D eta=0,sup=0;
  for(int k=0;k<NL+NR;k++){ Step*S=k<NL?SL+k:SR+k-NL; T vv,uu,eu,w,w1; tmul(&S->V,&S->V,&vv); tmul(&S->U,&S->U,&uu); teps(ec,eh,&uu,&eu); taxpy(&vv,1,&eu,&w);
    for(int qk=0;qk<NS;qk++){ D c,rr; trange(&w,(D)qk/NS,(D)(qk+1)/NS,1,&c,&rr); sup=mx(sup,c+rr); }
    tx(&w,S->x0,S->h,&w1); tx(&w1,S->x0,S->h,&w); D hh=ab(S->h);
    for(int i=0;i<S1;i++)for(int m=0;m<=M;m++){ I t={hh*((-w.c[m][i])/(m+1)),hh*(w.c[m][i]/(m+1))}; if(w.c[m][i]!=0&&t.n+t.h<0) fail("integral"); acc[i]=add(acc[i],t); }
    eta+=hh*w.r; }
  for(int i=0;i<S1;i++){ s->p[i]=mid(acc[i]); eta+=rad(acc[i],s->p[i]); }
  eta+=46*2.25*(nB+r[1])*(nB+r[1]); s->eta=eta;
  if(sab==4) sup=sup*1.25;
  GATE(sup+0.001<celltop[cell],"energy");   /* 0.001 bounds V^2+eps U^2 beyond x=9 */
  /* positivity of V and U */
  int inc=1; for(int k=0;k<NL+NR;k++){ int kk=k<NL?k:NL+NR-1-(k-NL); Step*S=kk<NL?SL+kk:SR+kk-NL;      /* left to right */
    for(int j=0;j<NS;j++){ int qk=kk<NL?j:NS-1-j; B V=S->v[qk],U=S->u[qk]; GATE(V.c-V.r>0,"positive-V");
      B t=badd(bmul(V,V),bneg(bmul(eb(),bmul(U,U)))); if(inc&&!(t.c-t.r>1)) inc=0;
      GATE(inc||U.c-U.r>0,"positive-U"); } }
  if(show) { GATE(s->A[0]<10&&s->p[0]<10&&s->p[0]>=1&&s->A[0]>=1,"print");      /* so 1e-12 and 1e-11 cover the cut digits of A and N */
    printf("cell %2d  eps %s +- %s  A %s  r_A %s  r_B %s  q %s  N %s  err %s  sup %s\n",cell,EXACT(ec),EXACT(0.75*eh),dec(s->A[0],13,0,'g'),dec(s->rA+1e-12,3,1,'e'),
      dec(s->rB,3,1,'e'),dec(qm,3,1,'e'),dec(s->p[0],12,0,'g'),dec(s->eta+1e-11,3,1,'e'),dec(sup,5,1,'g')); } }

/* polynomial and derivatives of N, enclosures for sigma in ball(m,w) */
static I hull(D lo,D hi){ I r={-lo,hi}; return r; }
static I pol(const D*p,int d,I x){ I v=pt(0); for(int i=S1-1;i>=d;i--){ D f=1; for(int k=0;k<d;k++) f*=i-k; v=add(mul(v,x),mul(pt(f),pt(p[i]))); } return v; }
static I sc(I a,D q){ I r={a.n/q,a.h/q}; return r; }                       /* q>0 */
static void Hfun(const Sol*s,D a,D b,I*H,I*dH){ D m=0.5*(a+b); I x=hull(a,b),d=sub(x,pt(m)),N[4];
  I c3=pol(s->p,3,x); D eta=s->eta;
  I n2=add(pol(s->p,2,pt(m)),mul(d,c3)),n1=add(pol(s->p,1,pt(m)),mul(d,n2)),n0=add(pol(s->p,0,pt(m)),mul(d,n1));
  N[0]=add(n0,ball(0,eta)); N[1]=sc(add(n1,ball(0,4*eta)),eh); N[2]=sc(sc(add(n2,ball(0,32*eta)),eh),eh);
  I e=add(pt(ec),mul(pt(eh),x)),op=add(pt(1),e),tw=mul(mul(pt(2),e),op);
  *H=add(mul(sub(mul(pt(3),e),pt(1)),N[0]),mul(tw,N[1]));
  *dH=add(mul(pt(3),N[0]),add(mul(add(pt(1),mul(pt(7),e)),N[1]),mul(tw,N[2]))); }

static void prof_mode(int f,int l){ static Sol prev; int st=0; D old=0;
  for(int c=f;c<=l;c++){ setcell(c,&ec,&eh); cur="profile"; solve(c,1);
    if(c>f){ D eo=old; I a=pt(0),b=pt(0),a2=pt(0),b2=pt(0);
      for(int i=S1-1;i>=0;i--){ a=add(mul(a,pt(.75)),pt(prev.A[i])); b=add(mul(b,pt(-.75)),pt(so.A[i])); a2=add(mul(a2,pt(.75)),pt(prev.B[i])); b2=add(mul(b2,pt(-.75)),pt(so.B[i])); }
      GATE(eo==ec-.75*eh,"glue-abscissa"); if(sab==5) a=add(a,pt(1e-6));
      /* The true solution of a cell lies within r/2 of its centre and is unique
       * within r.  So one solution inside the ball of the other suffices, in
       * either direction (the same direction for A and for B).               */
      D da=mag(sub(a,b)),db=mag(sub(a2,b2));
      GATE((da+.5*prev.rA<=so.rA&&db+.5*prev.rB<=so.rB)||(da+.5*so.rA<=prev.rA&&db+.5*so.rB<=prev.rB),"glue"); }
    old=ec+.75*eh; prev=so;
    int neg_=1,pos=1,inc=1; D q=0.75/16; for(int k=-16;k<16;k++){ I H,d; Hfun(&so,k*q,(k+1)*q,&H,&d);
      if(sab==6) H=neg(H);
      if(!(H.h<0)) neg_=0;
      if(!(H.n<0)) pos=0;
      if(!(d.n<0)) inc=0; }
    if(neg_){ GATE(st==0,"charge-sign"); printf("         H < 0\n"); }
    else if(pos){ GATE(st==1||(c==f&&f>0),"charge-sign"); st=1; printf("         H > 0\n"); }
    else { I H,d; Hfun(&so,-.75,-.75,&H,&d); GATE(st==0&&inc&&H.h<0,"charge-sign"); Hfun(&so,.75,.75,&H,&d); GATE(H.n<0,"charge-sign"); st=1;
      D a=-.75,b=.75; for(int k=0;k<60;k++){ D m=0.5*(a+b); Hfun(&so,m,m,&H,&d); if(H.h<0) a=m; else if(H.n<0) b=m; else break; }
      I e=add(pt(ec),mul(pt(eh),hull(a,b))); D el=-e.n,eu=e.h;
      D wl=lodiv(losub(1,eu),1+eu),wh=(1-el)/(-((-1)-el));
      printf("         H increasing, one zero: eps_c in [%s, %s]\n         omega_c in [%s, %s]\n",dec(el,17,0,'g'),dec(eu,17,1,'g'),dec(wl,17,0,'g'),dec(wh,17,1,'g')); }
  } }

/* ---- Evans function ----------------------------------------------------- */
/* Sheets.  csqrt_tm verifies one analytic nonzero root on the whole cell, so its
 * value at the centre decides the sheet: Re kappa>0, or on the cut E>1, where
 * Re kappa_g=0, the limit from Im E>0, which has Im kappa_g<0.  In the window
 * kappa_g=k sqrt(a_g) with Re sqrt(a_g)>0.                                  */
static int sheet(const C2*k,int cut){ D x=k->a[0][0][0],y=k->a[1][0][0]; return x>0||(cut&&x==0&&y<0); }
static void evE(EV*e,D x,D y,D hx,D hy,int window){ int br=1; C2 E,ep,one,t,u; ceps(&ep); cset(&one,1,0);
  czero(&t); t.a[0][0][0]=x; t.a[1][0][0]=y; t.a[0][0][1]=hx; t.a[1][0][1]=hy;
  if(!window){ E=t; e->E=E; cmul(&ep,&E,&e->eE); cadd(&one,1,&e->eE,&e->ag); cadd(&one,-1,&e->eE,&e->af);
    cadd(&one,-1,&E,&t); cmul(&t,&e->ag,&u); csqrt_tm(&u,&e->kg);
    if(sab==12){ C2 z; czero(&z); u=e->kg; cadd(&z,-1,&u,&e->kg); }
    br=sheet(&e->kg,x>1&&y==0); cadd(&one,1,&E,&t); cmul(&t,&e->af,&u); csqrt_tm(&u,&e->kf); }
  else { C2 k=t,k2; cmul(&k,&k,&k2); cadd(&one,-1,&k2,&E); e->E=E; cmul(&ep,&E,&e->eE); cadd(&one,1,&e->eE,&e->ag); cadd(&one,-1,&e->eE,&e->af);
    csqrt_tm(&e->ag,&u); br=sheet(&u,0); cmul(&k,&u,&e->kg); cadd(&one,1,&E,&t); cmul(&t,&e->af,&u); csqrt_tm(&u,&e->kf); }
  GATE(br&&sheet(&e->kf,0),"kappa-branch");
  if(sab==7){ C2 z; czero(&z); u=e->kg; cadd(&z,-1,&u,&e->kg); }           /* wrong sheet */
  balls(e); GATE(e->kg.r<1e-3&&e->kf.r<1e-3,"root-branch"); }
static C2 Fm; static D Fscale;
static void minors(const Col*a,const Col*b,C2*m){ int k=0; for(int i=0;i<4;i++)for(int j=i+1;j<4;j++){ C2 p,q; cmul(&a->y[i],&b->y[j],&p); cmul(&a->y[j],&b->y[i],&q); cadd(&p,-1,&q,&m[k++]); } }
static void evans(const EV*e,int window){ static Col L1,L2,R1,R2; static C2 l[6],r[6]; D n[3],wg[2];
  memset(&L1,0,sizeof L1); memset(&L2,0,sizeof L2); memset(&R1,0,sizeof R1); memset(&R2,0,sizeof R2);
  L1.y[0].a[0][0][0]=1; n[0]=n[1]=n[2]=0; wg[0]=wg[1]=1; column(SL,NL,e,&L1,n,wg);
  L2.y[2].a[0][0][0]=1; n[0]=n[1]=n[2]=0; wg[0]=wg[1]=1; column(SL,NL,e,&L2,n,wg);
  FB f=fbounds(e); D X=XT,nB=so.rB,Y2; for(int i=0;i<S1;i++) nB+=ab(so.B[i]); Y2=2.25*nB*nB;
  D g=2,ag=cup(e->bag),agm=clow(e->bag),kg=cup(e->bkg),nu=losub(e->bkg.x,e->bkg.r); GATE(agm>0,"tail-g");
  if(!window){ /* Re kf >= Re kg >= 0 holds on Re E >= 0 (paper, Lemma) */ nu=0; }
  else { GATE(f.rel>=e->bkg.x+e->bkg.r&&f.rel>=-nu,"decay-order"); if(nu<0) g=losub(2,2*(-nu)); GATE(g>0.5,"decay-order"); }
  C2 ome; cadd(&e->E,0,&e->E,&ome); ome.a[0][0][0]=losub(ome.a[0][0][0],1); D L=mx(ag,chypr(&ome)+1e-15);
  D kX=lomul(f.km,X),agX=lomul(agm,X),Kf=1/f.km+(1+1/kX)/f.am,Kg=2+1/agX;
  D th=2.2*Y2*0.5*(f.k+f.a+1/X),tg0=2.2*Y2*(1+1/agX);
  C2 one,t; cset(&one,1/X,0);
  /* column in f */
  { D tg=tg0*(0.5+L/4),q=th*Kf+tg*Kg; GATE(q<0.5,"tail"); D W=Kf*2*f.k*f.a*X/losub(1,q);
    R1.y[0]=e->af; cadd(&e->kf,1,&one,&t); R1.y[1]=t; D rc=R1.y[0].r,rd=R1.y[1].r+1e-16,p=toPM(&f,X,rc,rd);
    D eg=tg*W; n[0]=p; n[1]=p+th*W; n[2]=hyp(eg/X,(eg+eg/agX)/X); wg[0]=wg[1]=1; R1.y[0].r=R1.y[1].r=0; column(SR,NR,e,&R1,n,wg); }
  /* column in g */
  { D tg=tg0*(1/g+L/lomul(g,g)),q=th*Kf+tg*Kg; GATE(q<0.5,"tail"); D W=Kg*X*mx(ag,kg)/losub(1,q);
    R2.y[2]=e->ag; cadd(&e->kg,1,&one,&t); R2.y[3]=t; D eg=tg*W; n[0]=0; n[1]=th*W;
    n[2]=hyp(eg/X+R2.y[2].r,(eg+eg/agX)/X+R2.y[3].r+1e-16); wg[0]=wg[1]=1; R2.y[2].r=R2.y[3].r=0; column(SR,NR,e,&R2,n,wg); }
  minors(&L1,&L2,l); minors(&R1,&R2,r); static const int co[6]={5,4,3,2,1,0},sg[6]={1,-1,1,1,-1,1};
  C2 s; czero(&s); Fscale=1; for(int k=0;k<6;k++){ cmul(&l[k],&r[co[k]],&t); cadd(&s,sab==8&&k==1?1:sg[k],&t,&s); }
  Fm=s; D a=0,b=0; for(int k=0;k<6;k++){ a=mx(a,chypr(&l[k])); b=mx(b,chypr(&r[k])); } Fscale=a*b; }

/* winding on a slice [a,b] of sigma1: octants of the centres */
#define NW 8
typedef struct { int oct,start,n; int first; D worst; } Walk;
static int octant(D x,D y){ if(y>=0){ if(x>0) return y<x?0:1; return -x<y?2:3; } if(x<0) return -y<-x?4:5; return x<-y?6:7; }
/* recentre rows: q[i][j] coefficients in tau, sigma1 = m + w tau */
static int walk_cell(const C2*F,D a,D b,Walk*W,int sub){ D m=0.5*(a+b),w=mx(b-m,m-a); static I q[2][S1][S2];
  for(int c=0;c<2;c++)for(int j=0;j<S2;j++){ I p[S1]; for(int i=0;i<S1;i++) p[i]=pt(F->a[c][i][j]);
    for(int k=0;k<S1-1;k++)for(int i=S1-2;i>=k;i--) p[i]=add(p[i],mul(pt(m),p[i+1]));
    I wp=pt(1); for(int i=0;i<S1;i++){ q[c][i][j]=mul(p[i],wp); wp=mul(wp,pt(w)); } }
  for(int s=0;s<sub;s++){ D lo=-1+2.0*s/sub,hi=-1+2.0*(s+1)/sub,sm=0.5*(lo+hi),sw=0.5*(hi-lo),re[2],tot=F->r;
    for(int c=0;c<2;c++)for(int i=0;i<S1;i++){ I p[S2]; for(int j=0;j<S2;j++) p[j]=q[c][i][j];
      for(int k=0;k<S2-1;k++)for(int j=S2-2;j>=k;j--) p[j]=add(p[j],mul(pt(sm),p[j+1]));
      D v=1; for(int j=0;j<S2;j++){ if(!i&&!j){ re[c]=mid(p[0]); tot+=rad(p[0],re[c]); } else tot+=mag(p[j])*v; v=v*sw; } }
    D l=-((-re[0])*re[0]+(-re[1])*re[1]);   /* lower bound of |z|^2 */
    D ra=(4*tot*tot)/l; if(!(l>0)||!(ra<1)) return 0;
    if(ra>W->worst) W->worst=ra;
    int o=octant(re[0],re[1]);
    if(W->first){ GATE((o+2)%4>=1&&(o+2)%4<=2,"real-end"); W->start=W->oct=o; W->first=0; }
    else { int d=((o-W->oct)%8+8)%8; if(d>4) d-=8; if(d>2||d<-2) return 0; W->oct+=d; }
    W->n++; }
  return 1; }
#define NF 256
#define DEP 9
static C2 Fs[NF];
static int slice(int n,D a,D b,int dep,int ori,int want,D*worst,int*pieces){ Walk W; W.first=1; W.worst=0; W.n=0; W.oct=W.start=0; int ok=1;
  static const int sb[6]={1,2,4,8,16,32};
  for(int k=0;k<n&&ok;k++){ ok=0; for(int t=0;t<6&&!ok;t++){ Walk X=W; if(walk_cell(&Fs[k],a,b,&X,sb[t])){ W=X; ok=1; } } if(!ok&&dep>=DEP) printf("  lost at contour cell %d\n",k); }
  if(ok){ int o=((W.oct%4)+4)%4; GATE(o==3||o==0,"real-end"); int hi=W.oct+2+80,lo=W.start+2+80,c=ori*(hi/4-lo/4);
    if(c!=want){ printf("  count %d instead of %d\n",c,want); fail("winding-count"); }
    *worst=mx(*worst,W.worst); *pieces+=1; return 1; }
  if(dep>=DEP) return 0;
  D m=0.5*(a+b); return slice(n,a,m,dep+1,ori,want,worst,pieces)&&slice(n,m,b,dep+1,ori,want,worst,pieces); }

typedef struct { D x,y; } PT;
static int nodes(const PT*P,const int*n,int ns,PT*o){ int k=0; o[k++]=P[0]; for(int s=0;s<ns;s++) for(int i=1;i<=n[s];i++){ o[k].x=P[s].x+(P[s+1].x-P[s].x)*i/n[s]; o[k].y=P[s].y+(P[s+1].y-P[s].y)*i/n[s]; k++; } return k; }
#ifndef VS
#define VS 2
#endif
static int path1(D y0,int top,PT*o){ static const D xs[]={1.25,1.3125,1.390625,1.5,1.640625,1.8125,2.03125,2.3125,2.6875,3.1875,3.875,4.6875,5.5,6.25,6.875,7.3125,7.65625,8};
  PT P[]={{y0,0},{y0,.5},{1.25,.5},{1.25,0}}; int n[]={y0<.5?8:4,8,4}; int k=nodes(P,n,3,o); for(unsigned i=1;i<sizeof xs/sizeof xs[0];i++){ o[k].x=xs[i]; o[k++].y=0; }
  static const D ys[]={.375,.75,1.1875,1.6875,2.25,2.625}; for(unsigned i=0;i<sizeof ys/sizeof ys[0];i++){ o[k].x=8; o[k++].y=ys[i]; }
  for(int i=3*VS;i<=top*VS;i++){ o[k].x=8; o[k++].y=(D)i/VS; }
  for(int i=8*VS-1;i>=0;i--){ o[k].x=(D)i/VS; o[k++].y=top; } return k; }
static int path2(D kL,D kR,PT*o){ PT P[]={{kL,0},{kL,.65625},{kR,.65625},{kR,0}}; int n[]={4,4,kR>.8?8:4}; return nodes(P,n,3,o); }
/* two enclosures of F at the node shared by contour cells p and q must meet */
static void node_match(const C2*p,const C2*q){ for(int c=0;c<2;c++) for(int t=-3;t<=3;t+=3){ I u=pt(0),v=pt(0),s=pt(.25*t);
    for(int i=S1-1;i>=0;i--){ I a=pt(0),b=pt(0); for(int j=0;j<S2;j++){ a=add(a,pt(p->a[c][i][j])); b=add(b,pt(j&1?-q->a[c][i][j]:q->a[c][i][j])); }
      u=add(mul(u,s),a); v=add(mul(v,s),b); }
    u=add(u,ball(0,p->r)); v=add(v,ball(0,q->r)); GATE(-u.n<=v.h&&-v.n<=u.h,"node-match"); } }
static void run_path(int n,PT*o,int window,int f,int l,int want,const char*name){ D worst=0; int pc=0;
  for(int k=0;k+1<n;k++){ if(k<f||k>l) continue; D x=0.5*(o[k].x+o[k+1].x),y=0.5*(o[k].y+o[k+1].y),hx=o[k+1].x-x,hy=o[k+1].y-y;
    GATE(o[k].x==x-hx&&o[k].y==y-hy,"dyadic"); static EV e; memset(&e,0,sizeof e); cur=name; evE(&e,x,y,hx,hy,window); evans(&e,window); Fs[k-f]=Fm;
    if(!quiet){ CB b=cball(&Fm); printf("  %s %2d E=%.4f%+.4fi h=%.4f%+.4fi F=(%.4e,%.4e) var %.1e rem %.1e scale %.1e\n",name,k,x,y,hx,hy,b.x,b.y,b.r-Fm.r,Fm.r,Fscale); fflush(stdout);} }
  if(f==0&&l>=n-2){ if(sab==9) for(int q=0;q<2;q++)for(int i=0;i<S1;i++)for(int j=1;j<S2;j+=2) Fs[(n-1)/2].a[q][i][j]=-Fs[(n-1)/2].a[q][i][j];
    for(int k=0;k+2<n;k++) node_match(&Fs[k],&Fs[k+1]);
    int r=0; /* path 1 runs anticlockwise, path 2 clockwise in the kappa plane */
    r=slice(n-1,-.75,.75,0,window?-1:1,want,&worst,&pc); GATE(r,"winding-zero-free");
    printf("cell eps %s +- %s  %s: %d zero%s  (contour cells %d, slices %d, worst (2 rad/|F|)^2 %s [%a])\n",EXACT(ec),EXACT(.75*eh),name,want,want==1?"":"s",n-1,pc,dec(worst,4,1,'g'),worst); } }

/* enclosure of the model F at sigma1=s, sigma2=0 */
static I at(const C2*F,int q,D s){ I v=pt(0); for(int i=S1-1;i>=0;i--) v=add(mul(v,pt(s)),pt(F->a[q][i][0])); return add(v,ball(0,F->r)); }
static void fval(D x,D y,D s,I*re,I*im){ static EV e; memset(&e,0,sizeof e); cur="point"; evE(&e,x,y,0,0,0); evans(&e,0); *re=at(&Fm,0,s); *im=at(&Fm,1,s); }
/* phase invariance: F(0)=0 exactly */
static void trivial(void){ for(int t=-3;t<=3;t+=3){ I a,b; fval(0,0,.25*t,&a,&b); cur="E=0"; GATE(a.n>=0&&a.h>=0&&b.n>=0&&b.h>=0,"trivial-zero"); } }
static void sign0(void){ I a,b,q; setcell(0,&ec,&eh); cur="sign0"; solve(0,0); GATE(ec==.75*eh,"sign-origin");
  fval(0,5,-.75,&a,&q); fval(0,6,-.75,&b,&q); if(sab==11) b=neg(b);
  printf("eps 0  Re F(5i) in [%s, %s]  Re F(6i) in [%s, %s]\n",dec(-a.n,7,0,'e'),dec(a.h,7,1,'e'),dec(-b.n,7,0,'e'),dec(b.h,7,1,'e'));
  GATE((a.h<0&&b.n<0)||(a.n<0&&b.h<0),"sign-change"); printf("opposite signs of Re F (so F/alpha, since F/alpha is real and Re alpha > 0): one zero E=iy with 5<y<6\n"); }
static void points(void){ static const int cs[]={0,9,13,22,33}; static const D sg[]={-.75,.5,0,-.5,.25},E[][2]={{0,3},{.5,.5},{2,0},{8,4}};
  for(int i=0;i<5;i++){ setcell(cs[i],&ec,&eh); cur="points"; solve(cs[i],0); D s=sg[i],e=ec+eh*s; GATE(e-ec==eh*s,"dyadic");
    I a=pol(so.A,0,pt(s)),b=pol(so.B,0,pt(s)),n=pol(so.p,0,pt(s)),H,d; a=add(a,ball(0,so.rA)); b=add(b,ball(0,so.rB)); n=add(n,ball(0,so.eta)); Hfun(&so,s,s,&H,&d);
    printf("P %a A %a %a B %a %a N %a %a H %a %a\n",e,-a.n,a.h,-b.n,b.h,-n.n,n.h,-H.n,H.h);
    for(int j=0;j<4;j++){ I x,y; fval(E[j][0],E[j][1],s,&x,&y); printf("F %a %a %a %a %a %a %a\n",e,E[j][0],E[j][1],-x.n,x.h,-y.n,y.h); } } }

int main(int c,char**v){ _mm_setcsr(ROUND_UP); int a=1; if(c>1&&v[1][0]=='-'&&v[1][1]=='s'){ sab=atoi(v[1]+2); a=2; } if(a>=c) return 1;
  if(sab==10) _mm_setcsr(0x1F80);
  { volatile D x=1,y=3; GATE(x/y+(-x)/y>0,"rounding-mode"); }
  if(!strcmp(v[a],"profile")){ int f=0,l=NC-1; if(a+2<c){ f=atoi(v[a+1]); l=atoi(v[a+2]); } prof_mode(f,l); }
  else if(!strcmp(v[a],"evans")){ int k=atoi(v[a+1]); setcell(k,&ec,&eh); cur="evans"; quiet=getenv("VERB")==0; solve(k,0); int f=0,l=999,only=-1; if(a+4<c){ only=atoi(v[a+2]); f=atoi(v[a+3]); l=atoi(v[a+4]); }
    trivial();
    PT o[NF]; for(int s=0;s<2;s++) if(cellset[k]&(1<<s)){ int m; D kw=cellset[k]&8?.84375:.6875; const char*nm[2][2]={{"D1(0.703125)",kw>.8?"D2(0.84375)":"D2(0.6875)"},{"D1(0.25)","D2(0.9140625)"}};
      D kL=ec<.065||ec>.097?-.15625:-.40625; int w1=s?1:(cellset[k]&4?1:2),w2=s?1:cellD2[k];
      if(only<0||only==0){ m=path1(s?.25:.703125,celltop[k],o); run_path(m,o,0,f,l,w1,nm[s][0]); }
      if(only<0||only==1){ m=path2(kL,s?.9140625:kw,o); run_path(m,o,1,f,l,w2,nm[s][1]); } } }
  else if(!strcmp(v[a],"sign0")) sign0();
  else if(!strcmp(v[a],"points")) points();
  else return 1;
  return 0; }
