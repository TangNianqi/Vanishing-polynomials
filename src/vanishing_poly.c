#include "vanishing_poly.h"

//compute the Walsh-Hadamard transform: 'out' = H * 'in', 
//where 'H' is a 2^{\tau} * 2^{\tau} Hadamard matrix, 'in' and 'out' are column vector of length 2^{\tau}.
static void fast_Walsh_Hadamard_transform(int *out, int *in, int tau){
    int i = 0;
    if(tau < 0) return;
    if(tau == 0){
        out[0] = in[0];
    }
    else{
        int size = 1 << (tau - 1);
        fast_Walsh_Hadamard_transform(out       , in       , tau - 1);
        fast_Walsh_Hadamard_transform(out + size, in + size, tau - 1);
        int temp = 0;
        for(i = 0 ; i < size ; ++i){
            temp = out[i] + out[size + i];
            out[size + i] = out[i] - out[size + i];
            out[i] = temp;
        }
    }
}

//compute the inverse Walsh-Hadamard transform: 'out' = (1/2^{\tau}) * H * 'in'.
static void inverse_fast_Walsh_Hadamard_transform(int *out, int *in, int tau){
    if(tau < 0) return ;
    fast_Walsh_Hadamard_transform(out, in, tau);
    int size = 1 << tau;
    for(int i = 0 ; i < size ; ++i){
        out[i] = out[i] / size;
    }
}

//the precomputed Walsh-Hadamard transform of vector L = \log(\omega_l).
//this vector is initialized by the function 'init_FWHT'.
//the tranform L for \tau is stored from [hat_L + ((1 << tau) - 1)] to [hat_L + ((1 << tau) - 1) + (1 << tau) - 1].
static GFNUM hat_L[2 * GFSIZE] = {0};

//the precomputed Walsh-Hadamard transform of vector L = \log(\omega_l + \omega_{j * 2^{tau}}).
//this vector is initialized by the function 'init_FWHT'.
//hat_L_tau[tau * GFSIZE + j * (2^{tau})] stores the transform of \log(\omega_l + \omega_{j * 2^{tau}})
//tau = 0, 1, \dots, m, j = 0, 1, \dots, 2^m / 2^{\tau}.
static GFNUM hat_L_tau[(m + 1) * GFSIZE] = {0};

//initialize the vector 'hat_L'.
void init_FWHT(void){
    int i = 0;
    GFNUM log_tab[GFSIZE] = {0}; //logarithm of all elements in GF(2^m).
    log_tab[0] = 0;              //log(0) = 0
    for(i = 1 ; i < GFSIZE ; ++i){
        log_tab[i] = vec2pow[i];
    }
    for(i = 0 ; i <= m ; ++i){
        int tau = i;
        fast_Walsh_Hadamard_transform(hat_L + ((1 << tau) - 1), log_tab, tau);
    }

    for(i = 0 ; i <= m ; ++i){
        int tau = i;
        for(int j = 0 ; j < GFSIZE / (1 << tau) ; ++j){
            fast_Walsh_Hadamard_transform(hat_L_tau + tau * GFSIZE + j * (1 << tau), log_tab + j * (1 << tau), tau);
        }
    }
}

//compute the \Lambda_j(x) such that \Lambda_j(x) = \prod_{a\in E_j}(x - a).
//size = |E_j|
void compute_Lambdajx_by_FWHT(GFNUM *Lambdajx, GFNUM *E_j, int size, int tau, int j){
    int i = 0;

    int step = 1 << tau;

    memset(Lambdajx, 0, sizeof(GFNUM) * ((1 << tau) + 1));
    if(size == 0){ //if 'E_j' is empty
        Lambdajx[0] = 1;
    }
    else if(size == (1 << tau)){ //if |E_j| = 2^{\tau}, \Lambda_j(x) can be obtained immediately
        //\Lambda_j(x) is represented with respect to the basis \bar{X}.
        //\Lambda_j(x) = s_{\tau}(x) - s_{\tau}(\omega_{j * (1 << tau)})
        //= X_{(1 << tau)}(x) - s_{\tau}(\omega_{j * (1 << tau)})X_{0}(x)
        //=(1 / p[1 << tau])\bar{X}_{(1 << tau)}(x) - (s_{\tau}(\omega_{j * (1 << tau)}) / p[0])\bar{X}_{0}(x)
        Lambdajx[0]    = GF_MUL(s_beta[tau][j * step], GF_INV(p_inv[0])); 
        Lambdajx[step] = GF_MUL(1, GF_INV(p_inv[step])); 
    }
    else{
        int left = j * step, right = j * step + step;
        int *T = (int *) malloc (sizeof(int) * step);
        memset(T, 0, sizeof(int) * step);
        //determine T
        for(i = 0 ; i < size ; ++i){
            if(E_j[i] >= left && E_j[i] < right){
                T[E_j[i] - left] = 1; 
            }
        }

        int *hat_T = (int *) malloc (sizeof(int) * step);
        int *hat_W = (int *) malloc (sizeof(int) * step);
        int *W     = (int *) malloc (sizeof(int) * step);

        fast_Walsh_Hadamard_transform(hat_T, T, tau); //compute hat_T
        GFNUM *hat_L_tau = hat_L + (step - 1);  //get hat_L for current \tau

        for(i = 0 ; i < step ; ++i){
            hat_W[i] = hat_T[i] * hat_L_tau[i]; //compute hat_W
        }
        inverse_fast_Walsh_Hadamard_transform(W, hat_W, tau);
        for(i = 0 ; i < step ; ++i){
            W[i] %= (GFSIZE - 1); //ensure that \log(\Lambda_j(\omega_{j\cdot 2^{\tau} + l})) would not exceed 2^m - 2.
        }
        for(i = 0 ; i < step ; ++i){
            W[i] = pow2vec[W[i]];
            if(T[i] == 1){
                W[i] = 0;
            }
        }
        IFFT_bar_X(W, tau, omega[left], Lambdajx); //compute \Lambda_j(x).

        // for(i = 0 ; i < size ; ++i){
        //     if(substitution_bar_X(Lambdajx, size, E_j[i]) != GFZERO){
        //         printf("Lambda(%d) is wrong.\n", E_j[i]);
        //     }
        // }
        
        free(T);
        free(hat_T);
        free(hat_W);
        free(W);
    }
}

//compute the \Lambdax such that \Lambda(x) = \prod_{a\in E}(x - a). 
//size = |E| = deg(Lambda(x)) <= (1 << tau)
void compute_Lambdax_by_FWHT(GFNUM *Lambdax, GFNUM *E, int size){
    int i = 0;
    int tau = 0;

    memset(Lambdax, 0, sizeof(GFNUM) * (size + 1));

    for(tau = 0 ; (1 << tau) < size ; ++tau) ; //find \tau such that 2^{\tau} >= |E|.

    int step = 1 << tau;
    int eta  = GFSIZE / step;

    if(size >= GFSIZE){ //'|E|' should be less than GFSIZE.
        return ;
    }

    GFNUM *E_j      = (GFNUM *) malloc (sizeof(GFNUM) * step);
    GFNUM *Lambdajx = (GFNUM *) malloc (sizeof(GFNUM) * (step + 1));
    GFNUM *eval_Lambdajx = (GFNUM *) malloc (sizeof(GFNUM) * (step + 1));
    GFNUM *eval_Lambdax  = (GFNUM *) malloc (sizeof(GFNUM) * (step + 1));
    for(i = 0 ; i < step + 1 ; ++i) eval_Lambdax[i] = 1;
    
    for(int j = 0 ; j < eta ; ++j){
        int size_E_j = 0;
        for(i = 0 ; i < size ; ++i){
            if(E[i] >= (j * step) && E[i] < (j * step + step)){
                E_j[size_E_j++] = E[i];
            }
        }
        memset(Lambdajx, 0, sizeof(GFNUM) * (step + 1));
        compute_Lambdajx_by_FWHT(Lambdajx, E_j, size_E_j, tau, j);
        // print_vec(E_j, size_E_j);
        // print_vec(Lambdajx, step + 1);
        FFT_bar_X(Lambdajx, tau, 0, eval_Lambdajx);
        if(tau != m){
            eval_Lambdajx[step] = substitution_bar_X(Lambdajx, size_E_j, omega[step]);
            eval_Lambdax[step]  = GF_MUL(eval_Lambdax[step], eval_Lambdajx[step]);
        }
        for(i = 0 ; i < step; ++i){
            eval_Lambdax[i] = GF_MUL(eval_Lambdax[i], eval_Lambdajx[i]);
        }
    }
    if(tau != m){
        extended_IFFT_bar_X(eval_Lambdax, tau, omega[0], Lambdax);
    }
    else{
        IFFT_bar_X(eval_Lambdax, tau, omega[0], Lambdax);
    }

    free(E_j);
    free(Lambdajx);
    free(eval_Lambdajx);
    free(eval_Lambdax);
}

void compute_log_eval_Lambdajx_by_FWHT(GFNUM *log_eval_Lambdajx, GFNUM *E_j, int size, int tau, int j){
    int i = 0;

    int step = 1 << tau;

    if(size == 0){ //if 'E_j' is empty
        for(i = 0 ; i < step ; ++i){
            log_eval_Lambdajx[i] = 0;
        }
    }
    else if(size == (1 << tau)){ //if |E_j| = 2^{\tau}
        memset(log_eval_Lambdajx, 0, sizeof(GFNUM) * step);
        log_eval_Lambdajx[0] = step * hat_L_tau[tau * GFSIZE + j * step];
    }
    else{
        int left = j * step, right = j * step + step;
        int *T = (int *) malloc (sizeof(int) * step);
        memset(T, 0, sizeof(int) * step);
        //determine T
        for(i = 0 ; i < size ; ++i){
            if(E_j[i] >= left && E_j[i] < right){
                T[E_j[i] - left] = 1; 
            }
        }

        int *hat_T = (int *) malloc (sizeof(int) * step);

        fast_Walsh_Hadamard_transform(hat_T, T, tau); //compute hat_T
        GFNUM *hat_L_tau_temp = hat_L_tau + tau * GFSIZE + j * step;  //get hat_L for current \tau

        for(i = 0 ; i < step ; ++i){
            log_eval_Lambdajx[i] = hat_T[i] * hat_L_tau_temp[i];
        }

        free(T);
        free(hat_T);
    }
}

void compute_Lambdax_by_FWHT_v1(GFNUM *Lambdax, GFNUM *E, int size){
    int i = 0;
    int tau = 0;

    memset(Lambdax, 0, sizeof(GFNUM) * (size + 1));

    for(tau = 0 ; (1 << tau) < size ; ++tau) ; //find \tau such that 2^{\tau} >= |E|.

    int step = 1 << tau;
    int eta  = GFSIZE / step;

    if(size >= GFSIZE){ //'|E|' should be less than GFSIZE.
        return ;
    }

    GFNUM *E_j      = (GFNUM *) malloc (sizeof(GFNUM) * step);
    GFNUM *log_eval_Lambdajx = (GFNUM *) malloc (sizeof(GFNUM) * (step));
    GFNUM *eval_Lambdax  = (GFNUM *) malloc (sizeof(GFNUM) * (step));
    GFNUM *log_eval_Lambdax  = (GFNUM *) malloc (sizeof(GFNUM) * (step));
    for(i = 0 ; i < step; ++i) log_eval_Lambdax[i] = 0;

    int *hash_P0 = (int *) malloc (sizeof(int) * step);
    memset(hash_P0, 0, sizeof(int) * step);

    for(i = 0 ; i < size ; ++i){
        if(E[i] < step){
            hash_P0[E[i]] = 1;
        }
    }
    
    for(int j = 0 ; j < eta ; ++j){
        int size_E_j = 0;
        for(i = 0 ; i < size ; ++i){
            if(E[i] >= (j * step) && E[i] < (j * step + step)){
                E_j[size_E_j++] = E[i];
            }
        }
        compute_log_eval_Lambdajx_by_FWHT(log_eval_Lambdajx, E_j, size_E_j, tau, j);
        // print_vec(E_j, size_E_j);
        // print_vec(Lambdajx, step + 1);
        for(i = 0 ; i < step; ++i){
            log_eval_Lambdax[i] = (log_eval_Lambdax[i] + log_eval_Lambdajx[i]);
        }
    }

    inverse_fast_Walsh_Hadamard_transform(log_eval_Lambdax, log_eval_Lambdax, tau);

    for(i = 0 ; i < step ; ++i){
        log_eval_Lambdax[i] = log_eval_Lambdax[i] % (GFSIZE - 1);
        if(log_eval_Lambdax[i] < 0) log_eval_Lambdax[i] += GFSIZE - 1;
        eval_Lambdax[i] = pow2vec[log_eval_Lambdax[i]];
        if(hash_P0[i] == 1){
            eval_Lambdax[i] = 0;
        }
    }

    IFFT_bar_X(eval_Lambdax, tau, omega[0], Lambdax);

    if(size == step){
        Lambdax[step] = GF_MUL(1, GF_INV(p_inv[step]));
    }

    free(E_j);
    free(log_eval_Lambdajx);
    free(log_eval_Lambdax);
    free(eval_Lambdax);
    free(hash_P0);
}
