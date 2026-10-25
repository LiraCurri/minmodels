#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef __int128 i128;
#include "inv_gen.h"
static const int W[6]={2,2,3,3,4,6};
static long long gcdll(long long a,long long b){ if(a<0)a=-a; if(b<0)b=-b; while(b){long long t=a%b;a=b;b=t;} return a;}
static int vp128(i128 n,long long p){ int v=0; if(n<0)n=-n; if(n==0) return 100; while(n%p==0){n/=p;v++;} return v;}
static i128 ipow(i128 b,int e){ i128 r=1; while(e--) r*=b; return r;}
static void print128(i128 x,FILE*f){ char buf[64]; int i=63; buf[i]=0; int neg=x<0; if(neg)x=-x; if(x==0){fputc('0',f);return;} while(x){buf[--i]='0'+(int)(x%10); x/=10;} if(neg) fputc('-',f); fputs(buf+i,f);}
static int ceildiv(int a,int b){ /* ceil(a/b), b>0 */ return a>=0 ? (a+b-1)/b : -((-a)/b); }
int main(int argc,char**argv){
  int H=atoi(argv[1]); int c0lo=atoi(argv[2]), c0hi=atoi(argv[3]);
  long long c[8]; i128 N[6],I6; long long cnt=0;
  for(c[0]=c0lo;c[0]<c0hi;c[0]++) for(c[1]=-H;c[1]<=H;c[1]++) for(c[2]=-H;c[2]<=H;c[2]++) for(c[3]=-H;c[3]<=H;c[3]++)
  for(c[4]=-H;c[4]<=H;c[4]++) for(c[5]=-H;c[5]<=H;c[5]++) for(c[6]=-H;c[6]<=H;c[6]++) for(c[7]=-H;c[7]<=H;c[7]++){
    long long m=0,g=0; int fnz=0;
    for(int i=0;i<8;i++){ long long a=c[i]<0?-c[i]:c[i]; if(a>m)m=a; g=gcdll(g,c[i]); if(!fnz&&c[i]!=0) fnz=c[i]>0?1:-1; }
    if(m==0||fnz<0||g!=1) continue;
    inv_scaled(c,N,&I6); if(I6==0) continue;
    /* stratum */
    #define Z(i) (N[i]==0)
    const char*st;
    if(Z(0)&&Z(1)&&Z(3)&&Z(4)&&Z(5)&&!Z(2)) st="L6";
    else if(Z(0)&&Z(2)&&Z(3)&&Z(4)&&Z(5)&&!Z(1)) st="L7";
    else if(Z(2)&&Z(3)&&Z(5)&& N[0]*N[1]+2*N[4]==0) st="L4";
    else if(Z(0)&&Z(3)&&Z(4)&&Z(5)) st="L5";
    else if(Z(2)&&Z(3)) st="L1";
    else if(Z(5)&& N[0]*N[0]*N[1]+2*N[0]*N[4]-2*N[3]*N[3]==0 && N[0]*N[0]*N[2]+2*N[0]*N[1]*N[3]-8*N[3]*N[4]==0
            && 4*N[0]*N[1]*N[4]-N[0]*N[2]*N[3]-2*N[1]*N[3]*N[3]+8*N[4]*N[4]==0) st="L2";
    else if(Z(0)&&Z(1)&&Z(4)) st="L3";
    else st="U";
    /* canonical representative */
    int sup[6],ns=0,gw=0; for(int i=0;i<6;i++) if(N[i]!=0){sup[ns++]=i; gw=(int)gcdll(gw,W[i]);}
    int e[6]; for(int i=0;i<6;i++) e[i]=W[i]/gw;
    /* candidate primes: 2,3 and primes dividing gcd of N_i */
    long long primes[40]; int np=0; primes[np++]=2; primes[np++]=3;
    i128 G=0; for(int k=0;k<ns;k++){ i128 a=N[sup[k]]; if(a<0)a=-a; /* gcd 128 */ i128 x=G,y=a; while(y){i128 t=x%y;x=y;y=t;} G=x; }
    { i128 n=G; while(n%2==0)n/=2; while(n%3==0)n/=3; long long p=5;
      while((i128)p*p<=n){ if(n%p==0){primes[np++]=p; while(n%p==0)n/=p;} p+=2; }
      if(n>1){ if(n>(i128)9000000000000000000LL){fprintf(stderr,"big cofactor\n");} primes[np++]=(long long)n; } }
    i128 num=1,den=1; /* r_i = N_i * num^{e_i} / (den_i * den^{e_i})  handled per prime below */
    i128 r[6]; for(int i=0;i<6;i++) r[i]=N[i];
    i128 d[6]; for(int i=0;i<6;i++) d[i]=XI_DEN[i];
    for(int t=0;t<np;t++){ long long p=primes[t]; int v=-1000;
      for(int k=0;k<ns;k++){ int i=sup[k]; int val=vp128(N[i],p)-vp128((i128)XI_DEN[i],p); int cv=ceildiv(-val,e[i]); if(cv>v)v=cv; }
      if(v>0){ for(int i=0;i<6;i++) r[i]*=ipow(p,v*e[i]); }
      else if(v<0){ for(int i=0;i<6;i++) d[i]*=ipow(p,-v*e[i]); }
    }
    for(int i=0;i<6;i++){ if(r[i]%d[i]!=0){fprintf(stderr,"nonintegral!\n"); exit(1);} r[i]/=d[i]; }
    for(int k=0;k<ns;k++){ int i=sup[k]; if(e[i]%2==1){ if(r[i]<0){ for(int j=0;j<6;j++) if(e[j]%2==1) r[j]=-r[j]; } break; } }
    for(int i=0;i<6;i++){ print128(r[i],stdout); fputc(i<5?':':'\t',stdout); }
    printf("%lld\t%s\t",m,st);
    for(int i=0;i<8;i++) printf("%lld%c",c[i],i<7?',':'\n');
    cnt++;
  }
  fprintf(stderr,"%lld records\n",cnt); return 0;
}
