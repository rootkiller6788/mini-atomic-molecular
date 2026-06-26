#ifndef MOLECULAR_SYMMETRY_H
#define MOLECULAR_SYMMETRY_H
#define SYMMETRY_MAX_OPS 48
#define SYMMETRY_MAX_IRREPS 12

typedef enum { SYMOP_IDENTITY=0, SYMOP_ROTATION, SYMOP_REFLECTION, SYMOP_INVERSION, SYMOP_IMPROPER_ROTATION } SymmetryOpType;

typedef struct {
    SymmetryOpType type;
    int order;
    double axis[3];
    double point[3];
    char label[8];
} SymmetryOperation;

typedef struct {
    char label[8];
    int dimension;
    double characters[SYMMETRY_MAX_OPS];
    char basis_functions[10][16];
} IrrepInfo;

typedef struct {
    char schoenflies[8];
    int order;
    int num_classes;
    SymmetryOperation operations[SYMMETRY_MAX_OPS];
    int num_irreps;
    IrrepInfo irreps[SYMMETRY_MAX_IRREPS];
    int class_structure[SYMMETRY_MAX_OPS];
    int class_size[SYMMETRY_MAX_OPS];
} PointGroup;

int  determine_point_group(const double (*pos)[3], int n, const int *Z, char *pg);
int  point_group_load(const char *schoenflies, PointGroup *pg);
int  has_inversion_center(const double (*pos)[3], int n, const int *Z, double tol);
int  find_principal_axis(const double (*pos)[3], int n, const int *Z, double ax[3], int *ord, double tol);
int  has_horizontal_plane(const double (*pos)[3], int n, const int *Z, const double pax[3], double tol);
int  count_vertical_planes(const double (*pos)[3], int n, const int *Z, const double pax[3], double tol);
void apply_rotation(const double pt[3], const double ax[3], const double org[3], int n, double res[3]);
void apply_reflection(const double pt[3], const double nrm[3], const double org[3], double res[3]);
void apply_inversion(const double pt[3], const double cen[3], double res[3]);
void apply_improper_rotation(const double pt[3], const double ax[3], const double org[3], int n, double res[3]);
double character_for_operation(const IrrepInfo *irr, int op_cls);
void direct_product(const PointGroup *pg, int a, int b, double *coeffs);
void reduce_representation(const PointGroup *pg, const double *red, double *coeffs);
void build_salcs(const PointGroup *pg, int nb, const double (*bp)[3], int irr, double *coeffs, int *ns);
void projection_operator(const PointGroup *pg, int irr, const double *ao, int nb, double *salc);
int  is_dipole_allowed(const PointGroup *pg, int ini, int fin);
int  is_ir_active(const PointGroup *pg, int mode_irr);
int  is_raman_active(const PointGroup *pg, int mode_irr);
int  normal_mode_symmetry(const double (*disp)[3], int n, const PointGroup *pg);
#endif
