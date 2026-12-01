#include "FFT.h"

void test_FFT(void){
    int i = 0;

    long long loops = 0, maxloops = 50000;
    GFNUM f[GFSIZE] = {0};
    GFNUM F[GFSIZE] = {0};
    GFNUM beta      = 0;

    GFNUM t_f[GFSIZE] = {0};
    GFNUM t_F[GFSIZE] = {0};

    for(loops = 0 ; loops < maxloops ; ++loops){
        for(i = 0 ; i < GFSIZE ; ++i){
            f[i] = rand() % GFSIZE;
        }
        
        beta = rand() % GFSIZE;
        //fft
        FFT_bar_X(f, m, beta, F);

        for(i = 0 ; i < GFSIZE ; ++i){
            t_F[i] = substitution_bar_X(f, GFSIZE - 1, GF_ADD(omega[i], beta));
        }

        IFFT_bar_X(F, m, beta, t_f);

        for(i = 0 ; i < GFSIZE ; ++i){
            if(f[i] != t_f[i]){
                printf("FFT/IFFT is wrong!\n");
                getchar();
            }
            if(F[i] != t_F[i]){
                print_vec(f, GFSIZE);
                print_vec(F, GFSIZE);
                print_vec(t_F, GFSIZE);
                printf("FFT/substitution_bar is wrong!\n");
                getchar();
            }
        }
        printf("%.2f%%\r", (double)(loops) / maxloops * 100);
    }
}

void test_extended_IFFT(void){
    int i = 0;

    long long loops = 0, maxloops = 50000;
    GFNUM f[GFSIZE] = {0};
    GFNUM F[GFSIZE] = {0};
    GFNUM beta      = 0;
    int   mu        = 0;
    int   size      = 0;
    GFNUM t_f[GFSIZE] = {0};

    for(loops = 0 ; loops < maxloops ; ++loops){
        mu = rand() % m;
        size = 1 << mu;
        memset(f, 0, sizeof(GFNUM) * GFSIZE);
        for(i = 0 ; i <= size ; ++i){
            f[i] = rand() % GFSIZE;
        }
        
        beta = rand() % GFSIZE;
        //fft
        FFT_bar_X(f, m, beta, F);

        extended_IFFT_bar_X(F, mu, beta, t_f);

        for(i = 0 ; i <= size ; ++i){
            if(f[i] != t_f[i]){
                printf("extended IFFT is wrong!\n");
                getchar();
            }
        }
        printf("%.2f%%\r", (double)(loops) / maxloops * 100);
    }
}

int main(void){
    init_GF();
    test_FFT();
    test_extended_IFFT();
    return 0;
}