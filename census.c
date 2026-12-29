/* Erdős #48 finite census: phi(a), sigma(b) for a,b <= N.
   Segmented prime-factorisation sieve, checkpointed generation to a binary
   record file (uint32 phi, uint32 sigma per argument), then exact
   frequency analysis in value blocks. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <sys/stat.h>
static void die(const char*m){perror(m);exit(1);}
static unsigned long long fnv=1469598103934665603ULL;
static void fnv32(uint32_t x){for(int i=0;i<4;i++){fnv^=(x>>(8*i))&255;fnv*=1099511628211ULL;}}
int main(int argc,char**argv){
 if(argc<4){fprintf(stderr,"usage: census N datafile checkpointfile\n");return 2;}
 long N=atol(argv[1]); const char*data=argv[2]; const char*ckpt=argv[3];
 long B=1<<20;
 long startL=1; unsigned long long sphi=0,ssig=0,maxsig=0; long maxsig_n=0;
 unsigned long long dec_sp[8]={0},dec_ss[8]={0}; long dec_d[8]; int ndec=0;
 for(long d=1000000;d<=N;d*=10){dec_d[ndec++]=d; if(d>N/10)break;}
 /* resume */
 FILE*cf=fopen(ckpt,"r");
 if(cf){ long done=0; unsigned long long f=0;
   if(fscanf(cf,"%ld %llu %llu %llu %ld %llu",&done,&sphi,&ssig,&maxsig,&maxsig_n,&f)==6){
     struct stat st; if(stat(data,&st)==0 && st.st_size==(off_t)done*8 && done<=N){startL=done+1;fnv=f;printf("resume at %ld\n",startL);
       long gd; unsigned long long gp,gs; while(fscanf(cf,"%ld %llu %llu",&gd,&gp,&gs)==3) for(int di2=0;di2<ndec;di2++) if(gd==dec_d[di2]){dec_sp[di2]=gp;dec_ss[di2]=gs;} }
   } fclose(cf);
 }
 if(startL<=N){
  int LIM=40000; char*comp=calloc(LIM+1,1); int primes[5000],np=0;
  for(int i=2;i<=LIM;i++) if(!comp[i]){primes[np++]=i; if((long)i*i<=LIM) for(long j=1L*i;j<=LIM;j+=i) comp[j]=1;}
  uint32_t *rem=malloc(B*4),*phi=malloc(B*4),*rec=malloc(B*8); unsigned long long *sig=malloc(B*8);
  if(!rem||!phi||!sig||!rec) die("malloc");
  FILE*out=fopen(data,startL>1?"ab":"wb"); if(!out)die("data");
  long blocks=0;
  for(long L=startL;L<=N;L+=B){ long R=L+B-1; if(R>N)R=N; long sz=R-L+1;
   for(long i=0;i<sz;i++){rem[i]=phi[i]=(uint32_t)(L+i);sig[i]=1;}
   for(int pi=0;pi<np;pi++){ long p=primes[pi]; if(p*p>R && p>R) break;
    long s=(L+p-1)/p*p;
    for(long m=s;m<=R;m+=p){ long i=m-L; uint32_t r=rem[i]; if(r%p)continue;
      long pw=p; r/=p; while(r%p==0){r/=p;pw*=p;} rem[i]=r;
      phi[i]=phi[i]/(uint32_t)p*(uint32_t)(p-1);
      sig[i]*=(unsigned long long)((pw*p-1)/(p-1)); }
   }
   for(long i=0;i<sz;i++){ long n=L+i;
     if(n==1){phi[i]=1;sig[i]=1;}
     else if(rem[i]>1){uint32_t q=rem[i];phi[i]=phi[i]/q*(q-1);sig[i]*=q+1;}
     rec[2*i]=phi[i];rec[2*i+1]=sig[i]> (unsigned long long)N?0:(uint32_t)sig[i];fnv32(phi[i]);fnv32(rec[2*i+1]);
     sphi+=phi[i];ssig+=sig[i]; if(sig[i]>maxsig){maxsig=sig[i];maxsig_n=n;}
     for(int di2=0;di2<ndec;di2++) if(n==dec_d[di2]){dec_sp[di2]=sphi;dec_ss[di2]=ssig;}
   }
   if(fwrite(rec,8,sz,out)!=(size_t)sz)die("write");
   blocks++;
   if(blocks%16==0||R==N){ fflush(out);
     char tmp[1024]; snprintf(tmp,sizeof tmp,"%s.tmp",ckpt);
     FILE*t=fopen(tmp,"w"); if(!t)die("ckpt");
     fprintf(t,"%ld %llu %llu %llu %ld %llu\n",R,sphi,ssig,maxsig,maxsig_n,fnv);
     for(int di2=0;di2<ndec;di2++) if(dec_sp[di2]) fprintf(t,"%ld %llu %llu\n",dec_d[di2],dec_sp[di2],dec_ss[di2]);
     fclose(t);
     rename(tmp,ckpt); printf("checkpoint %ld/%ld\n",R,N); fflush(stdout);
   }
  }
  fclose(out); free(rem);free(phi);free(sig);free(rec);free(comp);
 }
 printf("generated N=%ld sumphi=%llu sumsigma=%llu maxsigma=%llu at %ld fnv=%016llx\n",N,sphi,ssig,maxsig,maxsig_n,fnv);
 { FILE*g=fopen("gen_sums.txt","w"); if(ndec&&dec_sp[ndec-1]==0&&startL>N){fclose(g);g=NULL;} if(g){ for(int di2=0;di2<ndec;di2++) fprintf(g,"%ld %llu %llu\n",dec_d[di2],dec_sp[di2],dec_ss[di2]); fclose(g);} }
 /* analysis at decades <=N, plus N. For D>10^8, one distribution pass
    into value-block files, then per-block frequency counts. */
 long decades[8]; int nd=0;
 for(long d=1000000;d<=N;d*=10){decades[nd++]=d; if(d>N/10)break;}
 if(nd==0||decades[nd-1]!=N)decades[nd++]=N;
 FILE*res=fopen("results.json","w"); if(!res)die("results");
 fprintf(res,"{\n \"problem\": 48, \"N\": %ld, \"sum_phi\": %llu, \"sum_sigma\": %llu,\n \"max_sigma\": %llu, \"max_sigma_at\": %ld, \"fnv1a64_records\": \"%016llx\",\n \"decades\": [",N,sphi,ssig,maxsig,maxsig_n,fnv);
 long VB=100000000;
 uint16_t *fp=malloc(VB*2),*fs=malloc(VB*2); uint32_t *buf=malloc((1<<20)*8);
 if(!fp||!fs||!buf)die("malloc2");
 for(int di=0;di<nd;di++){ long D=decades[di];
  unsigned long long dphi=0,dsig=0,common=0,pairs=0,acom=0,bcom=0,sp=0,ss=0;
  long maxfp=0,maxfpv=0,maxfs=0,maxfsv=0,largest_common=0;
  long nb=(D+VB-1)/VB;
  if(nb>1){
   /* distribution pass */
   FILE **pf=malloc(nb*sizeof(FILE*)),**sf=malloc(nb*sizeof(FILE*));
   uint32_t **pb=malloc(nb*sizeof(void*)),**sb=malloc(nb*sizeof(void*));
   long *pc=calloc(nb,8),*sc=calloc(nb,8); char name[64];
   for(long b=0;b<nb;b++){
     snprintf(name,sizeof name,"tmp_phi_%ld.bin",b); pf[b]=fopen(name,"wb");
     snprintf(name,sizeof name,"tmp_sig_%ld.bin",b); sf[b]=fopen(name,"wb");
     if(!pf[b]||!sf[b])die("tmp");
     pb[b]=malloc((1<<20)*4); sb[b]=malloc((1<<20)*4);
   }
   FILE*in=fopen(data,"rb"); if(!in)die("data read"); long left=D;
   while(left>0){ long chunk=left>(1<<20)?(1<<20):left;
     if(fread(buf,8,chunk,in)!=(size_t)chunk)die("read");
     for(long i=0;i<chunk;i++){ uint32_t pv=buf[2*i],sv=buf[2*i+1];
       long b=(pv-1)/VB; pb[b][pc[b]++]=pv; if(pc[b]==(1<<20)){fwrite(pb[b],4,pc[b],pf[b]);pc[b]=0;}
       if(sv>=1 && sv<=D){ b=(sv-1)/VB; sb[b][sc[b]++]=sv; if(sc[b]==(1<<20)){fwrite(sb[b],4,sc[b],sf[b]);sc[b]=0;} }
     } left-=chunk;
   }
   fclose(in);
   for(long b=0;b<nb;b++){ if(pc[b])fwrite(pb[b],4,pc[b],pf[b]); if(sc[b])fwrite(sb[b],4,sc[b],sf[b]);
     fclose(pf[b]);fclose(sf[b]);free(pb[b]);free(sb[b]); }
   free(pf);free(sf);free(pb);free(sb);free(pc);free(sc);
   printf("D=%ld distribution done\n",D);fflush(stdout);
  }
  for(long b=0;b<nb;b++){ long vlo=b*VB+1, vhi=vlo+VB-1; if(vhi>D)vhi=D; long vsz=vhi-vlo+1;
   memset(fp,0,vsz*2); memset(fs,0,vsz*2);
   if(nb==1){
     FILE*in=fopen(data,"rb"); if(!in)die("data read"); long left=D;
     while(left>0){ long chunk=left>(1<<20)?(1<<20):left;
       if(fread(buf,8,chunk,in)!=(size_t)chunk)die("read");
       for(long i=0;i<chunk;i++){ uint32_t pv=buf[2*i],sv=buf[2*i+1];
         if(pv>=vlo&&pv<=vhi)fp[pv-vlo]++;
         if(sv>=vlo&&sv<=vhi)fs[sv-vlo]++;
       } left-=chunk;
     } fclose(in);
   } else {
     char name[64]; FILE*in; size_t got;
     snprintf(name,sizeof name,"tmp_phi_%ld.bin",b); in=fopen(name,"rb"); if(!in)die("tmp read");
     while((got=fread(buf,4,1<<20,in))>0) for(size_t i=0;i<got;i++) fp[buf[i]-vlo]++;
     fclose(in); remove(name);
     snprintf(name,sizeof name,"tmp_sig_%ld.bin",b); in=fopen(name,"rb"); if(!in)die("tmp read");
     while((got=fread(buf,4,1<<20,in))>0) for(size_t i=0;i<got;i++) fs[buf[i]-vlo]++;
     fclose(in); remove(name);
   }
   for(long i=0;i<vsz;i++){ long v=vlo+i;
     if(fp[i]){dphi++; if(fp[i]>maxfp){maxfp=fp[i];maxfpv=v;}}
     if(fs[i]){dsig++; if(fs[i]>maxfs){maxfs=fs[i];maxfsv=v;}}
     if(fp[i]&&fs[i]){common++;pairs+=(unsigned long long)fp[i]*fs[i];acom+=fp[i];bcom+=fs[i];largest_common=v;}
   }
   printf("D=%ld values %ld-%ld done\n",D,vlo,vhi); fflush(stdout);
  }
  { FILE*g=fopen("gen_sums.txt","r"); long gd; unsigned long long gp,gs; sp=sphi;ss=ssig; if(g){while(fscanf(g,"%ld %llu %llu",&gd,&gp,&gs)==3) if(gd==D){sp=gp;ss=gs;} fclose(g);} }
  fprintf(res,"%s\n  {\"D\": %ld, \"distinct_phi\": %llu, \"distinct_sigma_le_D\": %llu, \"common_distinct\": %llu, \"pairs\": %llu, \"a_with_common_phi\": %llu, \"b_with_common_sigma_le_D\": %llu, \"max_phi_multiplicity\": %ld, \"max_phi_mult_value\": %ld, \"max_sigma_multiplicity_le_D\": %ld, \"max_sigma_mult_value\": %ld, \"largest_common\": %ld, \"sum_phi\": %llu, \"sum_sigma\": %llu}",
   di?",":"",D,dphi,dsig,common,pairs,acom,bcom,maxfp,maxfpv,maxfs,maxfsv,largest_common,sp,ss);
  printf("D=%ld distinct_phi=%llu distinct_sigma_le=%llu common=%llu pairs=%llu\n",D,dphi,dsig,common,pairs);
 }
 fprintf(res,"\n ]\n}\n"); fclose(res);
 return 0;
}
