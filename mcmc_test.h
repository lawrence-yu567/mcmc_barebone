#ifndef MCMC_TEST_H
#define MCMC_TEST_H

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>

#define DIM 2

double U(double *q);

void grad_U(double *q, double *grad);

double K(double *p);

void leapfrog(double *q, double *p, double epsilon, int L);

double randn();

void sampler(double *q, double epsilon, int n_samples, int L, double *samples);

#endif