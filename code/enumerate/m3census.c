/* enumerate points of M3(Q) of weighted moduli height <= B: canonical reps (xi0..xi5) with xi5^2 = F */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
typedef __int128 i128;
static i128 isqrt128(i128 n){ if(n<0) return -1; long double d=sqrtl((long double)n); i128 r=(i128)d; while(r*r>n) r--; while((r+1)*(r+1)<=n) r++; return r; }
static long long gcdll(long long a,long long b){ if(a<0)a=-a; if(b<0)b=-b; while(b){long long t=a%b;a=b;b=t;} return a;}
static int vp(i128 n,long long p){ if(n==0) return 100; if(n<0)n=-n; int v=0; while(n%p==0){n/=p;v++;} return v;}
static void print128(i128 x,FILE*f){ char buf[64]; int i=63; buf[i]=0; int neg=x<0; if(neg)x=-x; if(x==0){fputc('0',f);return;} while(x){buf[--i]='0'+(int)(x%10); x/=10;} if(neg) fputc('-',f); fputs(buf+i,f);}
int main(int argc,char**argv){
  int B=atoi(argv[1]); long long B2=B*B,B3=B*B*B,B4=B2*B2; i128 B12=(i128)B4*B4*B4; long long X0LO=argc>3?atoll(argv[2]):-B2, X0HI=argc>3?atoll(argv[3]):B2;
  long long cnt=0;
  int W[6]={2,2,3,3,4,6};
  for(long long x0=X0LO;x0<=X0HI;x0++) for(long long x1=-B2;x1<=B2;x1++) for(long long x2=0;x2<=B3;x2++) for(long long x3=-B3;x3<=B3;x3++){
    if(x2==0 && x3<0) continue;          /* one representative of lambda=-1 orbit */
    /* 216 F = 2 x0^3 x1^3 - 12 x0^3 x2^2 - 9 x0 x1^2 x3^2 - 36 x2 x3^3 + 108 x0 x2 x3 x4 + 54 x1 x3^2 x4 - 54 x0 x1 x4^2 - 108 x4^3 */
    i128 c0=2*(i128)x0*x0*x0*x1*x1*x1 - 12*(i128)x0*x0*x0*x2*x2 - 9*(i128)x0*x1*x1*x3*x3 - 36*(i128)x2*x3*x3*x3;
    i128 c1=108*(i128)x0*x2*x3 + 54*(i128)x1*x3*x3;
    i128 c2=-54*(i128)x0*x1;
    for(long long x4=-B4;x4<=B4;x4++){
      i128 v=c0+c1*x4+c2*(i128)x4*x4-108*(i128)x4*x4*x4;
      if(v<0 || v%216!=0) continue;
      i128 s2=v/216; if(s2>B12) continue;
      /* quadratic residue filter mod 64 */
      static int qr[64]={0}; static int init=0; if(!init){ for(int i=0;i<64;i++) qr[(i*i)&63]=1; init=1; }
      if(!qr[(int)(s2&63)]) continue;
      i128 s=isqrt128(s2); if(s*s!=s2) continue;
      for(int sg=0; sg<(s==0?1:2); sg++){
        i128 x5 = sg? -s : s;
        i128 xi[6]={x0,x1,x2,x3,x4,x5};
        /* I6 != 0 : 768 I6 = 96 x1^3 + 2 x0^2 x1 - 576 x2^2 + 144 x1 x4 + 3 x3^2 - 144 x2 x3 - 12 x0 x4 + 96 x5 */
        i128 I6=96*(i128)x1*x1*x1 + 2*(i128)x0*x0*x1 - 576*(i128)x2*x2 + 144*(i128)x1*x4 + 3*(i128)x3*x3 - 144*(i128)x2*x3 - 12*(i128)x0*x4 + 96*x5;
        if(I6==0) continue;
        /* canonical: support gcd, effective weights, primitivity at p<=B, sign */
        int sup[6],ns=0,g=0; for(int i=0;i<6;i++) if(xi[i]!=0){sup[ns++]=i; g=(int)gcdll(g,W[i]);}
        int e[6]; for(int i=0;i<6;i++) e[i]=W[i]/g;
        int prim=1;
        long long PB=1; for(int t=0;t<g;t++) PB*=B; for(long long p=2;p<=PB && prim;p++){ int isp=1; for(long long q=2;q*q<=p;q++) if(p%q==0){isp=0;break;} if(!isp) continue;
          int all=1; for(int k=0;k<ns;k++){ int i=sup[k]; if(vp(xi[i],p)<e[i]){all=0;break;} } if(all) prim=0; }
        if(!prim) continue;
        int ok=1; for(int k=0;k<ns;k++){ int i=sup[k]; if(e[i]%2==1){ if(xi[i]<0) ok=0; break; } }
        if(!ok) continue;
        for(int i=0;i<6;i++){ print128(xi[i],stdout); fputc(i<5?':':'\n',stdout); }
        cnt++;
      }
    }
  }
  fprintf(stderr,"%lld points\n",cnt); return 0;
}
