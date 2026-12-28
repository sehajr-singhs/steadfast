/* plant: averaged-switch EMT plant for the EMT3 study (written for Steadfast).
 *
 * One three-phase converter, LCL filter, Thevenin grid, in per unit (voltage: rated phase peak, current: rated phase
 * peak, time in seconds, inductance and capacitance given as reactance / susceptance at 60 Hz).
 *
 *   bridge v_b --R1+L1--> node n --R2+L2 (Dyn transformer leakage)--> PCC p --Rg+Lg--> grid EMF e
 *                           |                                          |
 *                         Rd+Cf                                 Rsh (30 pu) and the fault branch
 *
 * The converter side is three-wire: L1 and L2 currents have no zero-sequence component (projection onto the
 * zero-sum subspace), the filter capacitor star point floats. The grid side is grounded, so a single-line-to-ground
 * fault at the PCC draws zero-sequence current from the grid only (as through a Dyn step-up transformer).
 * States x = [i1(3), vc(3), i2(3), ig(3)]. The PCC voltage is algebraic: vp = (Gsh I + Gf)^-1 (i2 - ig).
 * Inputs u = [v_b(3), e(3)] are held over a step (zero-order hold), and the step is the exact ZOH discretisation
 * x+ = Phi x + Gam u (matrix exponential of the augmented system), so the stiff Rsh pole is integrated exactly.
 * One (Phi, Gam) per fault configuration: none, SLG (phase a to ground), LL (b to c), 3-phase to ground.
 */
#ifndef EMT3_PLANT_H
#define EMT3_PLANT_H

#define PL_NX 12
#define PL_NU 6
enum { PL_NOFAULT = 0, PL_SLG = 1, PL_LL = 2, PL_3PH = 3, PL_NCFG = 4 };

typedef struct {
    double X1, R1, Bc, Rd, X2, R2, Xg, Rg, Rsh, Rf;   /* pu at 60 Hz */
    double h;                                          /* step [s] */
    double Phi[PL_NCFG][PL_NX][PL_NX], Gam[PL_NCFG][PL_NX][PL_NU];
    double M[PL_NCFG][3][3];                           /* vp = M (i2 - ig) */
    double x[PL_NX];
} plant_t;

void plant_init(plant_t *p, double h);                 /* parameters must be set before */
void plant_step(plant_t *p, int cfg, const double vb[3], const double e[3]);
/* node voltage at the filter capacitor (vn = vc + Rd (i1 - i2)) and at the PCC, for the present state */
void plant_out(const plant_t *p, int cfg, double vn[3], double vp[3]);
#define PL_I1(p, k) ((p)->x[(k)])
#define PL_I2(p, k) ((p)->x[6 + (k)])
#define PL_IG(p, k) ((p)->x[9 + (k)])

#endif
