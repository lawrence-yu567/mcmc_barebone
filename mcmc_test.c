#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include "mcmc_test.h"

//this changes the size of the vector handled by the functions
#define DIM 2

//U sets the potential energy
double U(double *q){
    double sum = 0;
    for(int i = 0; i < DIM; i++){
        sum += q[i] * q[i];
    }
    return 0.5 * sum;
}


void grad_U(double *q, double *grad){
    for(int i = 0; i < DIM;  i++){
        grad[i] = q[i];
    }
}

double K(double *p){
    double sum = 0;
    for(int i = 0; i < DIM; i++){
        sum += p[i] * p [i] * 0.5;
    }
    return sum;
}


//the leapfrog integral
void leapfrog(double *q, double *p, double epsilon, int L){
    double grad[DIM];
    
    grad_U(q, grad);

    for(int i = 0; i<DIM; i++){
        p[i] -= epsilon * grad[i] * 0.5;
    }


    for(int i = 0; i < L; i++){
        for(int j = 0; j < DIM; j++){
            q[j] += epsilon * p[j];
        }

        grad_U(q, grad);
        double scale;

        if(i == L - 1){
            scale = 0.5;
        }else{
            scale = 1;
        }

        for (int i = 0; i < DIM; i++){
            p[i] -= scale * epsilon * grad[i];
        }
    }
}

double randn() {
    double u1, u2;
    do {
        u1 = (double)rand() / RAND_MAX;
    } while (u1 == 0.0);  // guard against log(0)
    u2 = (double)rand() / RAND_MAX;
    return sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
}

void sampler(double *q, double epsilon, int n_samples, int L, double *samples){
    double q_prop[DIM];
    double p[DIM];
    int n_accept = 0;

    for(int s = 0; s < n_samples; s++){
        for(int i = 0; i < DIM; i++){
            q_prop[i] = q[i];
        }

        for(int j = 0; j < DIM; j++){
            p[j] = randn();
        }

        double H = U(q) + K(p);
        leapfrog(q_prop, p, epsilon, L);

        double H_prop = U(q_prop) + K(p);

        double acc = H - H_prop;
        double u = ((double)rand() + 1.0) / ((double)RAND_MAX + 1.0);

        if(log(u) < acc){
            for(int i = 0; i < DIM; i++){
                q[i] = q_prop[i];
            }
            n_accept++;
        }

        for(int i = 0; i < DIM; i++){
            samples[s * DIM + i] = q[i];
        }
        printf("H_current=%.4f  H_proposed=%.4f  log_accept=%.4f\n",
       H, H_prop, acc);
    }

    printf("acceptance rate: %.2f%%\n", (double)100 * n_accept/n_samples);
}

