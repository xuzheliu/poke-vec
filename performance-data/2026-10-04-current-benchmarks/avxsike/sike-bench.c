#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <x86intrin.h>
#include BENCH_HEADER

/* Fixed public benchmark stream; this executable is not a cryptographic RNG. */
static uint64_t rng_state = UINT64_C(0x93c467e37db0c7a4);
int randombytes(unsigned char *out, unsigned long long n)
{
    for (unsigned long long j=0;j<n;j++) {
        rng_state ^= rng_state << 13;
        rng_state ^= rng_state >> 7;
        rng_state ^= rng_state << 17;
        out[j]=(unsigned char)rng_state;
    }
    return 0;
}
static uint64_t ticks(void)
{
    _mm_lfence();
    uint64_t t=__rdtsc();
    _mm_lfence();
    return t;
}
static int cmp(const void *a,const void *b)
{
    uint64_t x=*(const uint64_t *)a,y=*(const uint64_t *)b;
    return (x>y)-(x<y);
}
static uint64_t checksum=UINT64_C(1469598103934665603);
static void consume(const unsigned char *p,size_t n)
{
    for(size_t i=0;i<n;i++)checksum=(checksum^p[i])*UINT64_C(1099511628211);
}
int main(int argc,char **argv)
{
    int n=argc>1?atoi(argv[1]):100;
    if(n<1||n>10000)return 2;
    uint64_t *samples=calloc((size_t)n*3,sizeof(uint64_t));
    if(!samples)return 2;
    unsigned char sk[CRYPTO_SECRETKEYBYTES],pk[CRYPTO_PUBLICKEYBYTES];
    unsigned char ct[CRYPTO_CIPHERTEXTBYTES],ss[CRYPTO_BYTES],out[CRYPTO_BYTES];
    for(int i=-10;i<n;i++) {
        uint64_t start=ticks();
        int rc=KEYGEN(pk,sk);
        __asm__ volatile(""::"m"(pk),"m"(sk):"memory");
        uint64_t a=ticks();
        rc|=ENCAPS(ct,ss,pk);
        __asm__ volatile(""::"m"(ct),"m"(ss):"memory");
        uint64_t b=ticks();
        rc|=DECAPS(out,ct,sk);
        __asm__ volatile(""::"m"(out):"memory");
        uint64_t c=ticks();
        if(rc||memcmp(ss,out,CRYPTO_BYTES)) {
            fprintf(stderr,"roundtrip FAIL at %d\n",i);free(samples);return 1;
        }
        if(i>=0) {
            samples[i]=a-start;samples[n+i]=b-a;samples[2*n+i]=c-b;
            consume(pk,sizeof(pk));consume(ct,sizeof(ct));consume(ss,sizeof(ss));
        }
    }
    const char *names[]={"KeyGen","Encaps","Decaps"};
    for(int op=0;op<3;op++) {
        long double sum=0;
        for(int i=0;i<n;i++)sum+=samples[op*n+i];
        qsort(samples+op*n,(size_t)n,sizeof(uint64_t),cmp);
        double med=n%2?samples[op*n+n/2]:((double)samples[op*n+n/2-1]+samples[op*n+n/2])/2;
        printf("%s median=%.2f mean=%.2Lf TSC_ticks\n",names[op],med,sum/n);
    }
    printf("correctness=PASS samples=%d warmup=10 checksum=%016llx\n",n,(unsigned long long)checksum);
    free(samples);return 0;
}
