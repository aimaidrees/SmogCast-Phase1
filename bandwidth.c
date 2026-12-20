// STREAM-style triad to estimate sustainable memory bandwidth of the machine used for the baseline.
// gcc -O2 scripts/bandwidth.c -o /tmp/bw && /tmp/bw
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
int main(void){ size_t n=64u*1024*1024/8*4; double *a=malloc(n*8),*b=malloc(n*8),*c=malloc(n*8); for(size_t i=0;i<n;i++){a[i]=0;b[i]=1;c[i]=2;}
 double best=0; for(int r=0;r<8;r++){ struct timespec t0,t1; clock_gettime(CLOCK_MONOTONIC,&t0);
  for(size_t i=0;i<n;i++) a[i]=b[i]+3.0*c[i]; clock_gettime(CLOCK_MONOTONIC,&t1);
  double s=(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec); double gbs=3.0*n*8/s/1e9; if(gbs>best)best=gbs; }
 printf("triad bandwidth (best of 8): %.2f GB/s  (a[0]=%g)\n",best,a[0]); return 0; }
