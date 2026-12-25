// planes N outdir : writes bit planes of A_N = sum_{n=1}^N p_n 2^{N-n}.
// plane_k.bin (little-endian bit order, N bits padded to bytes): bit pos = N-n is bit k of p_n.
// Also prints p_{N+1}. Primes from primesieve (iterator).
#include <primesieve.hpp>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <string>
int main(int argc,char**argv){
  uint64_t N=strtoull(argv[1],0,10); std::string out=argv[2];
  const int K=36; uint64_t nbytes=(N+7)/8;
  std::vector<std::vector<uint8_t>> pl(K, std::vector<uint8_t>(nbytes,0));
  primesieve::iterator it; uint64_t maxp=0; int maxbit=0;
  for(uint64_t n=1;n<=N;n++){
    uint64_t p=it.next_prime(); uint64_t pos=N-n; uint64_t by=pos>>3; uint8_t m=1u<<(pos&7);
    uint64_t q=p; int k=0; while(q){ if(q&1){ if(k>=K){fprintf(stderr,"too big\n");return 1;} pl[k][by]|=m; if(k>maxbit)maxbit=k;} q>>=1;k++; }
    maxp=p;
  }
  uint64_t pN1=it.next_prime();
  for(int k=0;k<=maxbit;k++){ std::string f=out+"/plane_"+std::to_string(k)+".bin"; FILE*fo=fopen(f.c_str(),"wb"); fwrite(pl[k].data(),1,nbytes,fo); fclose(fo); }
  printf("N=%llu p_N=%llu p_N+1=%llu planes=%d\n",(unsigned long long)N,(unsigned long long)maxp,(unsigned long long)pN1,maxbit+1);
}
