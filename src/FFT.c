#include "FFT.h"

void FFT_bar_X(GFNUM *f, int mu, GFNUM beta, GFNUM *F){
    int i = 0 , j = 0, l = 0;
    
    int size = (1 << mu);
    memcpy(F, f, sizeof(GFNUM) * (size));
    int step = 0, step1 = 0;

    for(i = mu - 1 ; i >= 0 ; --i){
        step  = (1 << i);
        step1 = (1 << (i + 1));
        for(j = 0 ; j < size ; j += step1){
            for(l = j ; l < j + step ; ++l){
                F[l]        = GF_ADD(F[l], GF_MUL(para[i][beta ^ j], F[l + step]));
                F[l + step] = GF_ADD(F[l], F[l + step]);
            }
        }
    }
}

void IFFT_bar_X(GFNUM *F, int mu, GFNUM beta, GFNUM *f){
    int i = 0 , j = 0, l = 0;
    
    int size = (1 << mu);
    memcpy(f, F, sizeof(GFNUM) * (size));
    int step = 0, step1 = 0;

    for(i = 0 ; i < mu ; ++i){
        step  = (1 << i);
        step1 = (1 << (i + 1));
        for(j = 0 ; j < size ; j += step1){
            for(l = j ; l < j + step ; ++l){
                f[l + step] = GF_ADD(f[l], f[l + step]);
                f[l]        = GF_ADD(f[l], GF_MUL(para[i][beta ^ j], f[l + step]));
            }
        }
    }
}

void extended_IFFT_bar_X(GFNUM *F, int mu, GFNUM beta, GFNUM *f){
    int size = 1 << mu;
    GFNUM *hat_f = (GFNUM *) malloc (sizeof(GFNUM) * (size));
    IFFT_bar_X(F, mu, beta, hat_f);
    GFNUM temp = substitution_bar_X(hat_f, size - 1, GF_ADD(beta, omega[size]));
    f[size] = GF_ADD(F[size], temp);
    memcpy(f, hat_f, sizeof(GFNUM) * size);
    f[0] = GF_ADD(f[0], GF_MUL(para[mu][beta], f[size]));
    free(hat_f);
}
