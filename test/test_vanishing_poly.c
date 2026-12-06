#include "vanishing_poly.h"

//test the method for computing \Lambda_j(x)
void test_computing_Lambdajx(void){
    int i = 0;

    GFNUM Lambdajx[GFSIZE] = {0};
    GFNUM E_j[GFSIZE] = {0};
    int size = 0, tau = 0;

    E_j[0] = 4; E_j[1] = 5; E_j[2] = 6;
    size = 3;
    tau = 2;
    int j = 1;
    compute_Lambdajx_by_FWHT(Lambdajx, E_j, size, tau, j);

    print_vec(Lambdajx, size + 1);

    for(i = 0 ; i < size ; ++i){
        if(substitution_bar_X(Lambdajx, size, E_j[i]) != GFZERO){
            printf("Lambda(x) is wrong.\n");
        }
    }

    compute_log_eval_Lambdajx_by_FWHT(Lambdajx, E_j, size, tau, j);
}

//test the method for computing \Lambda(x).
void test_computing_Lambdax(void){
    int i = 0;

    int loops = 0, maxloops = 10000;

    int size_E = 0;
    int cnt    = 0;
    int *hash      = (int *) malloc (sizeof(int) * GFSIZE);
    int *E         = (int *) malloc (sizeof(int) * GFSIZE);
    GFNUM *Lambdax = (GFNUM *) malloc (sizeof(GFNUM) * (GFSIZE + 1));

    for(loops = 0 ; loops < maxloops ; ++loops){

        //**** random the set 'E' ****
        size_E = rand() % (GFSIZE);
        cnt = 0;
        memset(hash, 0, sizeof(int) * GFSIZE);
        while(cnt < size_E){
            E[cnt] = rand() % GFSIZE;
            if(hash[E[cnt]] == 1){
                continue;
            }
            else{
                hash[E[cnt]] = 1;
                ++cnt;
            }
        }
        //****************************

        compute_Lambdax_by_FWHT(Lambdax, E, size_E);
        
        for(i = 0 ; i < size_E ; ++i){
            if(substitution_bar_X(Lambdax, size_E, E[i]) != GFZERO){
                printf("Lambda(x) is wrong.\n");
                getchar();
            }
        }
        printf("%.2f%%\r", (double) loops / maxloops * 100);
    }

    free(hash);
    free(E);
    free(Lambdax);
}

//test the method for computing \Lambda(x) v1 version.
void test_computing_Lambdax_v1(void){
    int i = 0;

    int loops = 0, maxloops = 10000;

    int size_E = 0;
    int cnt    = 0;
    int *hash      = (int *) malloc (sizeof(int) * GFSIZE);
    int *E         = (int *) malloc (sizeof(int) * GFSIZE);
    GFNUM *Lambdax = (GFNUM *) malloc (sizeof(GFNUM) * (GFSIZE + 1));

    for(loops = 0 ; loops < maxloops ; ++loops){

        //**** random the set 'E' ****
        size_E = rand() % (GFSIZE);
        cnt = 0;
        memset(hash, 0, sizeof(int) * GFSIZE);
        while(cnt < size_E){
            E[cnt] = rand() % GFSIZE;
            if(hash[E[cnt]] == 1){
                continue;
            }
            else{
                hash[E[cnt]] = 1;
                ++cnt;
            }
        }
        //****************************

        compute_Lambdax_by_FWHT_v1(Lambdax, E, size_E);
        
        for(i = 0 ; i < size_E ; ++i){
            if(substitution_bar_X(Lambdax, size_E, E[i]) != GFZERO){
                printf("Lambda(x) is wrong.\n");
                getchar();
            }
        }
        printf("%.2f%%\r", (double) loops / maxloops * 100);
    }

    free(hash);
    free(E);
    free(Lambdax);
}

int main(void){
    init_GF();
    init_FWHT();
    // test_computing_Lambdajx();
    test_computing_Lambdax_v1();
    return 0;
}