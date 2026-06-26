#ifndef MOLECULAR_DYNAMICS_H
#define MOLECULAR_DYNAMICS_H
#include "molecular_basis.h"

typedef enum { OPT_STEEPEST_DESCENT=0, OPT_CONJUGATE_GRADIENT, OPT_NEWTON_RAPHSON, OPT_BFGS } OptimizationMethod;

typedef struct {
    double energy_tolerance;
    double gradient_rms_tolerance;
    double gradient_max_tolerance;
    double step_rms_tolerance;
    double step_max_tolerance;
    int max_iterations;
} OptConvergence;

typedef struct {
    int converged;
    int iterations;
    double initial_energy;
    double final_energy;
    double final_gradient_rms;
} OptResult;

typedef struct {
    int n_modes;
    int n_atoms;
    double *frequencies;
    double *reduced_masses;
    double *force_constants;
    double (*normal_modes)[3];
    double *ir_intensities;
    double *raman_activities;
} VibAnalysis;

void compute_gradient_fd(double (*ef)(const double (*)[3],int,void*), void *p, const double (*g)[3], int n, double (*grad)[3], double step);
int  steepest_descent_step(const double (*grad)[3], int n, double (*g)[3], double step);
int  conjugate_gradient_step(const double (*grad)[3], const double (*pg)[3], int n, double (*g)[3], double step);
int  newton_raphson_step(const Hessian *h, const double (*grad)[3], int n, double (*g)[3]);
OptResult geometry_optimization(double (*ef)(const double (*)[3],int,void*), void *p, int n, double (*g)[3], OptimizationMethod m, const OptConvergence *c);
Hessian *compute_hessian_fd(double (*ef)(const double (*)[3],int,void*), void *p, const double (*g)[3], int n, double step);
VibAnalysis *hessian_to_normal_modes(const Hessian *h, const double *masses, int n);
int  project_out_tr_rot(double (*evec)[3], const double *masses, int n, int nm);
void classify_normal_modes(const VibAnalysis *v, const int (*conn)[2], int nb);
void compute_ir_intensities(VibAnalysis *v, const double (*dd)[3][3], int n);
void vibrational_thermodynamics(const VibAnalysis *v, double T, double *ZPE, double *Ev, double *Cv, double *Sv);
void hessian_free(Hessian *h);
void vib_analysis_free(VibAnalysis *v);
void wilson_b_matrix(const double (*g)[3], int n, const int *bi, int nb, const int *ai, int na, double *B);
void hessian_cartesian_to_internal(const Hessian *Hc, const double *B, int ni, Hessian *Hi);
#endif
