/* Independent 2nd implementation: classic (non-segmented) sieves.
   phi by prime marking, sigma by divisor marking. N <= 20000000. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
int main(int argc,char**argv){
 long N=atol(argv[1]);
 uint32_t *phi=malloc((N+1)*4),*sig=calloc(N+1,4);
 char *comp=calloc(N+1,1);
 for(long i=0;i<=N;i++)phi[i]=i;
 for(long p=2;p<=N;p++) if(!comp[p]){ if(p*p<=N)for(long j=p*p;j<=N;j+=p)comp[j]=1;
   for(long m=p;m<=N;m+=p)phi[m]-=phi[m]/p; }
 phi[1]=1;
 for(long d=1;d<=N;d++) for(long m=d;m<=N;m+=d) sig[m]+=d;
 uint32_t *fp=calloc(N+1,4),*fs=calloc(N+1,4);
 unsigned long long sp=0,ss=0;
 for(long i=1;i<=N;i++){sp+=phi[i];ss+=sig[i];fp[phi[i]]++; if(sig[i]<=N)fs[sig[i]]++;}
 unsigned long long dphi=0,dsig=0,common=0,pairs=0,acom=0,bcom=0;
 long maxfp=0,maxfpv=0,maxfs=0,maxfsv=0,lc=0;
 for(long v=1;v<=N;v++){
  if(fp[v]){dphi++;if(fp[v]>maxfp){maxfp=fp[v];maxfpv=v;}}
  if(fs[v]){dsig++;if(fs[v]>maxfs){maxfs=fs[v];maxfsv=v;}}
  if(fp[v]&&fs[v]){common++;pairs+=(unsigned long long)fp[v]*fs[v];acom+=fp[v];bcom+=fs[v];lc=v;}
 }
 printf("{\"D\": %ld, \"distinct_phi\": %llu, \"distinct_sigma_le_D\": %llu, \"common_distinct\": %llu, \"pairs\": %llu, \"a_with_common_phi\": %llu, \"b_with_common_sigma_le_D\": %llu, \"max_phi_multiplicity\": %ld, \"max_phi_mult_value\": %ld, \"max_sigma_multiplicity_le_D\": %ld, \"max_sigma_mult_value\": %ld, \"largest_common\": %ld, \"sum_phi\": %llu, \"sum_sigma\": %llu}\n",
  N,dphi,dsig,common,pairs,acom,bcom,maxfp,maxfpv,maxfs,maxfsv,lc,sp,ss);
 return 0;
}
