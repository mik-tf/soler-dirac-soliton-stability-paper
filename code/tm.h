/* tm.h: Taylor-model arithmetic for soler_cert.c.
 * One rounding mode (toward +infinity) for the whole run.  No libm call, no
 * hardware square root, no fused multiply-add.  An upper bound is computed
 * directly; a lower bound of z is minus an upper bound of -z.             */
#ifndef TM_H
#define TM_H
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <xmmintrin.h>

#define ROUND_UP 0x5F80u          /* MXCSR: round up, exceptions masked */
#define M  18                     /* degree in the step variable s      */
#define N1 7                      /* degree in sigma1 (epsilon)         */
#define N2 8                      /* degree in sigma2 (spectral)        */
#define S1 (N1+1)
#define S2 (N2+1)

typedef double D;
typedef struct { D n, h; } I;     /* the interval [-n, h]               */

static const char *cur="start"; static int quiet=0;
static void fail(const char *g){ printf("GATE FAIL %s (%s)\n",g,cur); exit(2); }
#define GATE(c,name) do{ if(!(c)) fail(name); }while(0)
static inline D ab(D x){ return x<0?-x:x; }
/* a NaN in either argument is returned, so that it fails the next test */
static inline D mx(D a,D b){ return a>b||a!=a?a:b; }
static inline D mn(D a,D b){ return a<b||a!=a?a:b; }
static inline I pt(D a){ I r={-a,a}; return r; }
static inline I ball(D c,D r){ I z={-c+r,c+r}; return z; }
static inline I add(I a,I b){ I r={a.n+b.n,a.h+b.h}; return r; }
static inline I neg(I a){ I r={a.h,a.n}; return r; }
static inline I sub(I a,I b){ return add(a,neg(b)); }
static inline I mul(I a,I b){
  D al=-a.n,bl=-b.n;
  D h=mx(mx(a.h*b.h,al*bl),mx(a.h*bl,al*b.h));
  D n=mx(mx((-a.h)*b.h,(a.n)*bl),mx((-a.h)*bl,(a.n)*b.h));
  I r={n,h}; return r; }
static inline D mag(I a){ return mx(mx(a.n,a.h),0); }
static inline D mid(I a){ return 0.5*(a.h-a.n); }
static inline D rad(I a,D m){ return mx(mx(a.h-m,a.n+m),0); }
/* upper bound of sqrt(x), x>=0: Heron in rounding up never falls below it */
static D usqrt(D x){
  GATE(x>=0,"usqrt"); if(x==0) return 0;
  D r=1; int i;                       /* r = 2^i with r*r >= x */
  for(i=0;i<540&&r*r<x;i++) r*=2;
  for(i=0;i<540&&0.25*r*r>x;i++) r*=0.5;
  for(i=0;i<40;i++){ D q=0.5*(r+x/r); if(!(q<r)) break; r=q; }
  return r; }
static inline D hyp(D a,D b){ return usqrt(a*a+b*b); }
static inline D lodiv(D a,D b){ return -((-a)/b); }      /* lower bound a/b */
static inline D lomul(D a,D b){ return -((-a)*b); }
static inline D losub(D a,D b){ return -(b-a); }


/* real Taylor model in (s,sigma1), sup norm remainder r on |s|<=1,|sigma1|<=1 */
typedef struct { D c[M+1][S1]; D r; } T;
static D tnorm(const T*a){ D s=0; for(int m=0;m<=M;m++)for(int i=0;i<S1;i++)s+=ab(a->c[m][i]); return s; }
static void tmul(const T*a,const T*b,T*o){
  D H[M+1][S1],N[M+1][S1],r=0,tb[M+1][S1+1];
  memset(H,0,sizeof H); memset(N,0,sizeof N);
  for(int m=0;m<=M;m++){ tb[m][S1]=0; for(int i=S1-1;i>=0;i--) tb[m][i]=tb[m][i+1]+ab(b->c[m][i]); }
  for(int m=0;m<=M;m++)for(int i=0;i<S1;i++){ D p=a->c[m][i],q=-p,pa=ab(p); if(p==0)continue;
    for(int k=0;k<=M;k++){ if(m+k>M){ r+=pa*tb[k][0]; continue; }
      for(int j=0;i+j<S1;j++){ H[m+k][i+j]+=p*b->c[k][j]; N[m+k][i+j]+=q*b->c[k][j]; }
      if(i) r+=pa*tb[k][S1-i]; } }
  D na=tnorm(a),nb=tnorm(b); r+=na*b->r+nb*a->r+a->r*b->r;
  for(int m=0;m<=M;m++)for(int i=0;i<S1;i++){ I z={N[m][i],H[m][i]}; D v=mid(z); o->c[m][i]=v; r+=rad(z,v); }
  o->r=r; }
/* o = a + f*b, f a double */
static void taxpy(const T*a,D f,const T*b,T*o){ D r=a->r+ab(f)*b->r;
  for(int m=0;m<=M;m++)for(int i=0;i<S1;i++){ I z=add(pt(a->c[m][i]),mul(pt(f),pt(b->c[m][i]))); D v=mid(z); r+=rad(z,v); o->c[m][i]=v; }
  o->r=r; }
/* o = (e0+e1 sigma1) * a */
static void teps(D e0,D e1,const T*a,T*o){ D r=(ab(e0)+ab(e1))*a->r; T q;
  for(int m=0;m<=M;m++){ for(int i=0;i<S1;i++){ I z=mul(pt(e0),pt(a->c[m][i])); if(i) z=add(z,mul(pt(e1),pt(a->c[m][i-1])));
      D v=mid(z); r+=rad(z,v); q.c[m][i]=v; } r+=ab(e1)*ab(a->c[m][S1-1]); }
  q.r=r; *o=q; }
/* centre and radius of a on s in [s0,s1], |sigma1|<=sg */
static void trange(const T*a,D s0,D s1,D sg,D*c,D*rr){
  D sm=0.5*(s0+s1); I v=pt(0); D dv=0,o=0,g;
  for(int m=M;m>=0;m--){ v=add(mul(v,pt(sm)),pt(a->c[m][0])); if(m) dv=dv*s1+m*ab(a->c[m][0]); }
  for(int m=M;m>=0;m--){ D q=0; g=sg; for(int i=1;i<S1;i++){ q+=g*ab(a->c[m][i]); g=g*sg; } o=o*s1+q; }
  *c=mid(v); *rr=rad(v,*c)+dv*mx(s1-sm,sm-s0)+o+a->r; }

/* complex Taylor model in (sigma1,sigma2) */
typedef struct { D a[2][S1][S2]; D r; } C2;
static D cnorm(const C2*z){ D s=0; for(int i=0;i<S1;i++)for(int j=0;j<S2;j++) s+=ab(z->a[0][i][j])+ab(z->a[1][i][j]); return s; }
static void czero(C2*z){ memset(z,0,sizeof *z); }
static D cround(D H[2][S1][S2],D N[2][S1][S2],D v[2][S1][S2]){ D r=0;
  for(int q=0;q<2;q++)for(int i=0;i<S1;i++)for(int j=0;j<S2;j++){ I z={N[q][i][j],H[q][i][j]}; D c=mid(z); v[q][i][j]=c; r+=rad(z,c); }
  return r; }
/* accumulate sg*k*y into H,N; returns the bound of the discarded orders */
static D cacc(const C2*k,D y[2][S1][S2],int sg,D H[2][S1][S2],D N[2][S1][S2]){
  D r=0,suf[S1][S2+1];
  for(int i=0;i<S1;i++){ suf[i][S2]=0; for(int j=S2-1;j>=0;j--) suf[i][j]=suf[i][j+1]+ab(y[0][i][j])+ab(y[1][i][j]); }
  for(int i=0;i<S1;i++)for(int j=0;j<S2;j++){ D x=k->a[0][i][j],w=k->a[1][i][j]; if(x==0&&w==0) continue;
    D ka=ab(x)+ab(w); if(sg<0){ x=-x; w=-w; }
    D nx=-x,nw=-w;
    for(int p=0;p<S1;p++){ if(i+p>N1){ r+=ka*suf[p][0]; continue; }
      if(j) r+=ka*suf[p][S2-j];
      D*yr=y[0][p],*yi=y[1][p],*hr=H[0][i+p]+j,*nr=N[0][i+p]+j,*hi=H[1][i+p]+j,*ni=N[1][i+p]+j;
      int L=S2-j;
      if(x!=0) for(int q=0;q<L;q++){ hr[q]+=x*yr[q]; nr[q]+=nx*yr[q]; hi[q]+=x*yi[q]; ni[q]+=nx*yi[q]; }
      if(w!=0) for(int q=0;q<L;q++){ hr[q]+=nw*yi[q]; nr[q]+=w*yi[q]; hi[q]+=w*yr[q]; ni[q]+=nw*yr[q]; } } }
  return r; }
static void cmul(const C2*a,const C2*b,C2*o){ D H[2][S1][S2],N[2][S1][S2]; memset(H,0,sizeof H); memset(N,0,sizeof N);
  C2 t; D r=cacc(a,((C2*)b)->a,1,H,N); r+=cnorm(a)*b->r+cnorm(b)*a->r+a->r*b->r;
  r+=cround(H,N,t.a); t.r=r; *o=t; }
static void cadd(const C2*a,D f,const C2*b,C2*o){ C2 t; D r=a->r+ab(f)*b->r;   /* f = +1 or -1 */
  for(int q=0;q<2;q++)for(int i=0;i<S1;i++)for(int j=0;j<S2;j++){ I z=add(pt(a->a[q][i][j]),pt(f*b->a[q][i][j])); D c=mid(z); r+=rad(z,c); t.a[q][i][j]=c; }
  t.r=r; *o=t; }
/* square root branch: p = given model, o a verified model of the analytic root */
static void csqrt_tm(const C2*p,C2*o){
  D x=p->a[0][0][0],y=p->a[1][0][0],m=hyp(x,y),a,b; C2 q,d; czero(&q);
  if(y==0&&x<0){ a=0; b=-usqrt(-x); }
  else if(x>=0){ a=usqrt(0.5*(m+x)); b=y/(2*a); }
  else { b=usqrt(0.5*(m-x)); if(y<0) b=-b; a=y/(2*b); }
  q.a[0][0][0]=a; q.a[1][0][0]=b; D dd=2*(a*a+b*b);
  for(int i=0;i<S1;i++)for(int j=0;j<S2;j++){ if(!i&&!j) continue; D sr=p->a[0][i][j],si=p->a[1][i][j];
    for(int k=0;k<=i;k++)for(int l=0;l<=j;l++){ if((!k&&!l)||(k==i&&l==j)) continue;
      D u=q.a[0][k][l],v=q.a[1][k][l],w=q.a[0][i-k][j-l],z=q.a[1][i-k][j-l]; sr-=u*w-v*z; si-=u*z+v*w; }
    q.a[0][i][j]=(sr*a+si*b)/dd; q.a[1][i][j]=(si*a-sr*b)/dd; }
  cmul(&q,&q,&d); cadd(&d,-1,p,&d); D del=cnorm(&d)+d.r;
  D rest=0; for(int i=0;i<S1;i++)for(int j=0;j<S2;j++) if(i||j) rest+=ab(q.a[0][i][j])+ab(q.a[1][i][j]);
  D lo=losub(mx(ab(a),ab(b)),rest);
  if(!(lo>0)||!(del<lomul(lo,lo))){ q.r=1e300; *o=q; return; }
  q.r=del/lo; *o=q; }
#endif
