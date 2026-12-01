/*
 * @Description: Implement the Lin-Chung-Han (LCH) FFT.
 * @Author: Nianqi Tang
 * @Date: 2026-11-29 20:14:05
 * @LastEditors: Nianqi Tang
 * @LastEditTime: 2026-11-29 21:31:12
 */

#ifndef _FFT_H_
#define _FFT_H_

#include "GF.h"

//LCH FFT, FFT(f, mu, beta) = F,
//where F[i] = f(\omega_i + \omega_{\beta}), deg(f(x)) < 2^{\mu},
//i = 0, 1, \dots, 2^{\mu} - 1.
void FFT_bar_X(GFNUM *f, int mu, GFNUM beta, GFNUM *F);

//LCH IFFT, IFFT(F, mu, beta) = f,
//where f(\omega_i + \omega_{\beta}) = F[i], deg(f(x)) < 2^{\mu}.
//i = 0, 1, \dots, 2^{\mu} - 1.
void IFFT_bar_X(GFNUM *F, int mu, GFNUM beta, GFNUM *f);

//extended LCH IFFT, IFFT(F, mu, beta) = f
//where f(\omega_i + \omega_{\beta}) = F[i], deg(f(x)) <= 2^{\mu}.
//i = 0, 1, \dots, 2^{\mu}.
void extended_IFFT_bar_X(GFNUM *F, int mu, GFNUM beta, GFNUM *f);

#endif