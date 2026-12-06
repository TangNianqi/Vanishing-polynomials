/*
 * @Description: Computing vanishing polynomials with fast Walsh-Hadamard transform.
 * @Author: Nianqi Tang
 * @Date: 2026-11-30 01:00:00
 * @LastEditors: Nianqi Tang
 * @LastEditTime: 2026-11-30 01:00:00
 */

#ifndef _VANISHING_POLY_H_
#define _VANISHING_POLY_H_

#include "FFT.h"

//initialize the vector 'hat_L'.
void init_FWHT(void);

//compute the \Lambda_j(x) such that \Lambda_j(x) = \prod_{a\in E_j}(x - a).
//size = |E_j|
void compute_Lambdajx_by_FWHT(GFNUM *Lambdajx, GFNUM *E_j, int size, int tau, int j);

//compute the \Lambdax such that \Lambda(x) = \prod_{a\in E}(x - a). 
//size = |E| = deg(Lambda(x)) <= (1 << tau)
//Lambdax needs (2^{\tau} + 1) spaces.
void compute_Lambdax_by_FWHT(GFNUM *Lambdax, GFNUM *E, int size);

//compute the logarithm evaluations of \Lambda_j(x) at P_0 before inverse FWHT, where \Lambda_j(x) = \prod_{a\in E_j}(x - a).
//size = |E_j|
//log_eval_Lambdajx needs (2^{\tau}) spaces.
void compute_log_eval_Lambdajx_by_FWHT(GFNUM *log_eval_Lambdajx, GFNUM *E_j, int size, int tau, int j);

//compute the \Lambdax such that \Lambda(x) = \prod_{a\in E}(x - a). 
//size = |E| = deg(Lambda(x)) <= (1 << tau)
//Lambdax needs (2^{\tau} + 1) spaces.
void compute_Lambdax_by_FWHT_v1(GFNUM *Lambdax, GFNUM *E, int size);
#endif