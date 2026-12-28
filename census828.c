// Census of pairs (n,a), 1<=a<=AMAX, n<=N, with phi(n) | n+a.
// Segmented totient sieve. Usage: census828 N AMAX > hits.txt
// Output lines "a n" sorted by n then a. Summary to stderr.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#ifdef _OPENMP
#include <omp.h>
#endif
int main(int argc,char**argv){
 long long N = argc>1? atoll(argv[1]) : 1000000000LL;
 int AMAX = argc>2? atoi(argv[2]) : 1000;
 long long LIM = (long long)sqrt((double)N)+1;
 char *comp = calloc(LIM+1,1);
 int *primes = malloc((LIM+1)*sizeof(int)); int np=0;
 for(long long i=2;i<=LIM;i++) if(!comp[i]){primes[np++]=(int)i; if(i*i<=LIM) for(long long j=i*i;j<=LIM;j+=i) comp[j]=1;}
 const long long SEG = 1<<20;
 long long nseg = (N+SEG)/SEG;
 // per-segment hit buffers to keep output ordered
 char **bufs = calloc(nseg,sizeof(char*));
 long long *counts = calloc(nseg,sizeof(long long));
 #pragma omp parallel
 {
  uint64_t *phi = malloc(SEG*sizeof(uint64_t));
  #pragma omp for schedule(dynamic,1)
  for(long long s=0;s<nseg;s++){
   long long lo = s*SEG+1; if(lo<1) lo=1;
   long long hi = lo+SEG-1; if(hi>N) hi=N;
   if(lo>hi){bufs[s]=strdup("");continue;}
   long long m = hi-lo+1;
   for(long long i=0;i<m;i++) phi[i]=(uint64_t)(lo+i);
   for(int pi=0;pi<np;pi++){
     long long p=primes[pi];
     long long start = (lo+p-1)/p*p;
     for(long long j=start;j<=hi;j+=p){
       uint64_t *v=&phi[j-lo];
       *v -= *v/(uint64_t)p;
     }
   }
   // phi(1)=1 by convention here (formula gives 1): ok, 1 | 1+a always
   size_t cap=1<<16, len=0; char *buf=malloc(cap);
   long long cnt=0;
   for(long long i=0;i<m;i++){
     long long n=lo+i; long long ph=phi[i];
     if(ph==0) continue;
     long long r = n % ph;
     long long a0 = (r==0)? ph : ph-r; // smallest a>=1 with ph | n+a, unless r==0 then a=ph (a=0 excluded)
     for(long long a=a0;a<=AMAX;a+=ph){
       if(len+32>cap){cap*=2;buf=realloc(buf,cap);}
       len += sprintf(buf+len,"%lld %lld\n",a,n);
       cnt++;
     }
   }
   buf[len]=0; bufs[s]=buf; counts[s]=cnt;
  }
  free(phi);
 }
 long long total=0;
 for(long long s=0;s<nseg;s++){ fputs(bufs[s],stdout); total+=counts[s]; }
 fprintf(stderr,"N=%lld AMAX=%d hits=%lld\n",N,AMAX,total);
 return 0;
}
