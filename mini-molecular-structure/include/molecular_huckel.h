#ifndef MOLECULAR_HUCKEL_H
#define MOLECULAR_HUCKEL_H
#define HUCKEL_MAX_ATOMS 64

typedef struct {
    int n_atoms;
    int connectivity[HUCKEL_MAX_ATOMS][HUCKEL_MAX_ATOMS];
    double alpha[HUCKEL_MAX_ATOMS];
    double beta;
    double eigenvalues[HUCKEL_MAX_ATOMS];
    double eigenvectors[HUCKEL_MAX_ATOMS][HUCKEL_MAX_ATOMS];
} HuckelSystem;

void huckel_build_matrix(HuckelSystem *sys);
void huckel_set_heteroatom(HuckelSystem *sys, int idx, double h, double k);
void huckel_linear_polyene(HuckelSystem *sys, int n);
void huckel_cyclic_polyene(HuckelSystem *sys, int n);
int  huckel_polycyclic(HuckelSystem *sys, const char *name);
int  huckel_diagonalize(HuckelSystem *sys, int max_iter, double tol);
double huckel_verify(const HuckelSystem *sys);
double huckel_pi_energy(const HuckelSystem *sys, int n_electrons);
double huckel_delocalization_energy(const HuckelSystem *sys, int n_electrons);
double huckel_homo(const HuckelSystem *sys, int n_electrons);
double huckel_lumo(const HuckelSystem *sys, int n_electrons);
double huckel_gap(const HuckelSystem *sys, int n_electrons);
void huckel_charge_density(const HuckelSystem *sys, int ne, double *q);
double huckel_bond_order(const HuckelSystem *sys, int ne, int i, int j);
double huckel_free_valence(const HuckelSystem *sys, int idx, int ne);
void huckel_frontier_density(const HuckelSystem *sys, int ne, double *fe, double *fn);
int  huckel_aromaticity_rule(int n_pi);
double huckel_aromatic_stabilization(const HuckelSystem *sys, int ne);
void frost_musulin_energies(int n, double beta, double *e);
double huckel_linear_energy(int n, int k, double alpha, double beta);
double huckel_cyclic_energy(int n, int k, double alpha, double beta);
double huckel_coefficient_linear(int n, int k, int j);
#endif
