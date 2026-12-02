/* Exhaustive certification of h_min for a list of target moduli points.
 * Enumerates every primitive cubic map with |c_i| <= H and c0 in [c0lo, c0hi), first nonzero entry positive, nonzero resultant,
 * and prints every map whose canonical moduli point is one of the targets: key \t height \t coefficients.
 * Prefilter: exact absolute invariants J = (xi1/xi0, xi2^2/xi0^3, xi3^2/xi0^3, xi2 xi3/xi0^3, xi4/xi0^2, xi5/xi0^3) (all targets have xi0 != 0),
 * hashed; a hit is confirmed by the canonical representative of census3.c (copied verbatim), compared as a string with the target key.
 * Usage: certify_enum H c0lo c0hi targets.txt   (targets: one canonical key per line, xi0:...:xi5)
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef __int128 i128;
#include "inv_gen.h"
static const int W[6]={2,2,3,3,4,6};
static long long gcdll(long long a,long long b){ if(a<0)a=-a; if(b<0)b=-b; while(b){long long t=a%b;a=b;b=t;} return a;}
static i128 gcd128(i128 a,i128 b){ if(a<0)a=-a; if(b<0)b=-b; while(b){i128 t=a%b;a=b;b=t;} return a;}
static int vp128(i128 n,long long p){ int v=0; if(n<0)n=-n; if(n==0) return 100; while(n%p==0){n/=p;v++;} return v;}
static i128 ipow(i128 b,int e){ i128 r=1; while(e--) r*=b; return r;}
static int ceildiv(int a,int b){ return a>=0 ? (a+b-1)/b : -((-a)/b); }
static int sprint128(i128 x,char*out){ char buf[64]; int i=63; buf[i]=0; int neg=x<0; if(neg)x=-x; if(x==0){buf[--i]='0';} while(x){buf[--i]='0'+(int)(x%10); x/=10;} if(neg) buf[--i]='-'; strcpy(out,buf+i); return 63-i; }

static uint64_t mix(uint64_t h, uint64_t v){ h ^= v + 0x9e3779b97f4a7c15ULL + (h<<6) + (h>>2); h ^= h>>31; h *= 0xbf58476d1ce4e5b9ULL; return h; }
static uint64_t hfrac(uint64_t h, i128 num, i128 den){ i128 g=gcd128(num,den); if(g==0) g=1; num/=g; den/=g; if(den<0){num=-num;den=-den;}
  h=mix(h,(uint64_t)num); h=mix(h,(uint64_t)(num>>64)); h=mix(h,(uint64_t)den); h=mix(h,(uint64_t)(den>>64)); return h; }
/* xi_i = X[i]/Dn[i] as fractions */
static uint64_t jhash(const i128 X[6], const i128 Dn[6]){
  uint64_t h=1469598103934665603ULL;
  i128 a=X[0], b=Dn[0];                           /* xi0 = a/b */
  h=hfrac(h, X[1]*b, Dn[1]*a);                    /* xi1/xi0 */
  h=hfrac(h, X[2]*X[2]*b*b*b, Dn[2]*Dn[2]*a*a*a); /* xi2^2/xi0^3 */
  h=hfrac(h, X[3]*X[3]*b*b*b, Dn[3]*Dn[3]*a*a*a);
  h=hfrac(h, X[2]*X[3]*b*b*b, Dn[2]*Dn[3]*a*a*a);
  h=hfrac(h, X[4]*b*b, Dn[4]*a*a);
  h=hfrac(h, X[5]*b*b*b, Dn[5]*a*a*a);
  return h;
}
/* canonical key string, as in census3.c */
static void canon(const i128 N[6], char*out){
  int sup[6],ns=0,gw=0; for(int i=0;i<6;i++) if(N[i]!=0){sup[ns++]=i; gw=(int)gcdll(gw,W[i]);}
  int e[6]; for(int i=0;i<6;i++) e[i]=W[i]/gw;
  long long primes[40]; int np=0; primes[np++]=2; primes[np++]=3;
  i128 G=0; for(int k=0;k<ns;k++){ i128 a=N[sup[k]]; if(a<0)a=-a; i128 x=G,y=a; while(y){i128 t=x%y;x=y;y=t;} G=x; }
  { i128 n=G; while(n%2==0)n/=2; while(n%3==0)n/=3; long long p=5;
    while((i128)p*p<=n){ if(n%p==0){primes[np++]=p; while(n%p==0)n/=p;} p+=2; }
    if(n>1){ primes[np++]=(long long)n; } }
  i128 r[6]; for(int i=0;i<6;i++) r[i]=N[i];
  i128 d[6]; for(int i=0;i<6;i++) d[i]=XI_DEN[i];
  for(int t=0;t<np;t++){ long long p=primes[t]; int v=-1000;
    for(int k=0;k<ns;k++){ int i=sup[k]; int val=vp128(N[i],p)-vp128((i128)XI_DEN[i],p); int cv=ceildiv(-val,e[i]); if(cv>v)v=cv; }
    if(v>0){ for(int i=0;i<6;i++) r[i]*=ipow(p,v*e[i]); }
    else if(v<0){ for(int i=0;i<6;i++) d[i]*=ipow(p,-v*e[i]); }
  }
  for(int i=0;i<6;i++){ if(r[i]%d[i]!=0){fprintf(stderr,"nonintegral!\n"); exit(1);} r[i]/=d[i]; }
  for(int k=0;k<ns;k++){ int i=sup[k]; if(e[i]%2==1){ if(r[i]<0){ for(int j=0;j<6;j++) if(e[j]%2==1) r[j]=-r[j]; } break; } }
  int pos=0; for(int i=0;i<6;i++){ pos+=sprint128(r[i],out+pos); if(i<5) out[pos++]=':'; } out[pos]=0;
}

#define TB (1<<20)
static uint64_t th[TB]; static int tidx[TB];
static char (*tkeys)[96]; static int nt=0;

int main(int argc,char**argv){
  int H=atoi(argv[1]); int c0lo=atoi(argv[2]), c0hi=atoi(argv[3]);
  FILE*f=fopen(argv[4],"r"); tkeys=malloc(sizeof(*tkeys)*200000); char line[256];
  for(int i=0;i<TB;i++) tidx[i]=-1;
  while(fgets(line,sizeof line,f)){ line[strcspn(line,"\r\n")]=0; if(!*line) continue;
    i128 X[6],Dn[6]; char*p=line; for(int i=0;i<6;i++){ X[i]=(i128)strtoll(p,&p,10); Dn[i]=1; if(*p==':')p++; }
    if(X[0]==0) continue;
    strcpy(tkeys[nt],line); uint64_t h=jhash(X,Dn); unsigned s=(unsigned)(h&(TB-1));
    while(tidx[s]>=0) s=(s+1)&(TB-1); th[s]=h; tidx[s]=nt; nt++; }
  fprintf(stderr,"%d targets\n",nt);
  long long c[8]; i128 N[6],I6; long long cnt=0,hits=0; char key[128];
  i128 Dn[6]; for(int i=0;i<6;i++) Dn[i]=XI_DEN[i];
  for(c[0]=c0lo;c[0]<c0hi;c[0]++) for(c[1]=-H;c[1]<=H;c[1]++) for(c[2]=-H;c[2]<=H;c[2]++) for(c[3]=-H;c[3]<=H;c[3]++)
  for(c[4]=-H;c[4]<=H;c[4]++) for(c[5]=-H;c[5]<=H;c[5]++) for(c[6]=-H;c[6]<=H;c[6]++) for(c[7]=-H;c[7]<=H;c[7]++){
    long long m=0,g=0; int fnz=0;
    for(int i=0;i<8;i++){ long long a=c[i]<0?-c[i]:c[i]; if(a>m)m=a; g=gcdll(g,c[i]); if(!fnz&&c[i]!=0) fnz=c[i]>0?1:-1; }
    if(m==0||fnz<0||g!=1) continue;
    inv_scaled(c,N,&I6); if(I6==0||N[0]==0) continue;
    cnt++;
    uint64_t h=jhash(N,Dn); unsigned s=(unsigned)(h&(TB-1));
    while(tidx[s]>=0){ if(th[s]==h){ canon(N,key); if(strcmp(key,tkeys[tidx[s]])==0){
          printf("%s\t%lld\t",key,m); for(int i=0;i<8;i++) printf("%lld%c",c[i],i<7?',':'\n'); hits++; } }
      s=(s+1)&(TB-1); }
  }
  fprintf(stderr,"%lld maps with xi0 != 0, %lld hits\n",cnt,hits); return 0;
}
