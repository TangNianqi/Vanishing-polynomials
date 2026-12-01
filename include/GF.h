/*
 * @Description: Implement the Galois field GF(2^m) by look-up table.
 * @Author: Nianqi Tang
 * @Date: 2026-11-29 20:10:02
 * @LastEditors: Nianqi Tang
 * @LastEditTime: 2026-11-29 20:10:02
 */

#ifndef _GF_H_
#define _GF_H_

#include "stdio.h"
#include "stdlib.h"
#include "string.h"
#include "assert.h"
#include "time.h"

#define GFZERO 0
#define m 8            //GF(2^m)
#define GFSIZE (1 << m) //2^m
#define primpoly 0435 //primitive polynomial for generating the field.
//0435 = (binary) 000 100 011 101 = x^{8} + x^4 + x^3 + x^2 + 1.

typedef int GFNUM;      //field element

extern int   pow2vec[GFSIZE]; //pow2vec[i] => x^i, where x = \alpha is the primitive root.
extern int   vec2pow[GFSIZE]; //vec2pow[i] => i = x^{vec2pow[i]}.
extern GFNUM v[m];            //the basis of GF(2^m) over GF(2), we set v[i] = 1 << i here.
extern GFNUM omega[GFSIZE];   //so omega[i] = i.
extern GFNUM s_beta[m][GFSIZE]; //s_beta[i][j] = s_{i}(j) = s_{i}(\omega_j), where s_i(x) is the subspace polynomial.
extern GFNUM p_inv[GFSIZE];     //the inverse of p, which connects the bases \mathbb{X} and \hat{\mathbb{X}}.
extern GFNUM para[m][GFSIZE];   //para[i][j] = s_{i}(j) / s_{i}(v_i).

/*
the primitive polynomials table for various fields.
m       poly
m = 2   7
m = 3   013
m = 4   023
m = 5   045
m = 6   0103
m = 7   0211
m = 8   0435
m = 9   01021
m = 10  02011
m = 11  04005
m = 12  010123  
m = 13  020033
m = 14  042103
m = 15  0100003
m = 16  0200055
*/

//function for initializing the field.
int init_GF(void);

//field addition
GFNUM GF_ADD(GFNUM a, GFNUM b);

//field multiplication
GFNUM GF_MUL(GFNUM a, GFNUM b);

//field inversion
GFNUM GF_INV(GFNUM a);

//substitute 'beta' into the polynomial 'poly', which is represented with respect to \hat{\mathbb{X}}.
GFNUM substitution_bar_X(GFNUM *poly, int deg, GFNUM beta);

//print the GFNUM vector.
void print_vec(GFNUM *v, int n);

#endif