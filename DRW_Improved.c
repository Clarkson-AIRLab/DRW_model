/***********************************************************************
UDF for implementing the Discrete Random Walk model
The Clarkson University
Aerosol and Intrumentation Lab
Mechanical & Aerospace Engg
Author: Sreekesh Kookkal
Advisor: Dr. Suresh Dhaniyala
Original: May 2022 || Modified Nov 2025

DRW UDF for ANSYS Fluent Works for 2024 R2
Improved DRW of Mofakham & Ahmadi (2020), Eq. (27): FIC = 1/(1 + Stk)
Works with k-omega (SST, standard) and k-epsilon models.

Fluent setup:
   - Turbulent Dispersion = None
   - DPM > UDF > User Variables: Number of Scalars = 10
   - Scalar Update: drw_update   Body Force: drw_body_force
   - Drag law (injection): drw_drag
************************************************************************/
#include "udf.h"
#include "dpm.h"

#define STK_EXP      1.0      /* FIC = 1/(1 + Stk), Mofakham & Ahmadi Eq. 27 */
#define CMU          0.09
#define C_TL         0.15
#define URMS_FACTOR  1.0      /* sigma = sqrt(2k/3), as in Mofakham & Ahmadi */
#define SMALL1       1.0e-19
#define BIG_TIME     1.0e10

/* per-particle storage: 10 user reals */
#define AGE(p)        P_USER_REAL(p,0)
#define GRAND(p,i)    P_USER_REAL(p,1+(i))
#define DRIFT(p,i)    P_USER_REAL(p,4+(i))
#define UPRIME(p,i)   P_USER_REAL(p,7+(i))

#define Q_K   0
#define Q_O   1
#define Q_D   2

/* ---------------- turbulence quantities ---------------------------- */
static int is_k_omega(Thread *t)
{
    return NNULLP(THREAD_STORAGE(t, SV_O));
}

static real dissipation(cell_t c, Thread *t)
{
    if (is_k_omega(t))
        return CMU*MAX(C_K(c,t), 0.0)*MAX(C_O(c,t), SMALL1);
    return MAX(C_D(c,t), SMALL1);
}

static real qval(cell_t c, Thread *t, int q)
{
    if (q == Q_K) return C_K(c,t);
    if (q == Q_O) return C_O(c,t);
    return C_D(c,t);
}

/* gradient: Fluent's stored value if in memory, else Green-Gauss */
static void get_grad(cell_t c, Thread *t, int q, real g[ND_ND])
{
    int n, i;
    Svar sv = (q == Q_K) ? SV_K_G : (q == Q_O) ? SV_O_G : SV_D_G;

    if (NNULLP(THREAD_STORAGE(t, sv)))
    {
        real *G = (q == Q_K) ? C_K_G(c,t) : (q == Q_O) ? C_O_G(c,t) : C_D_G(c,t);
        for (i = 0; i < ND_ND; i++) g[i] = G[i];
        return;
    }

    {
        real qc  = qval(c, t, q);
        real vol = C_VOLUME(c, t);

        for (i = 0; i < ND_ND; i++) g[i] = 0.0;

        c_face_loop(c, t, n)
        {
            face_t  f  = C_FACE(c, t, n);
            Thread *tf = C_FACE_THREAD(c, t, n);
            real A[ND_ND], qf;

            F_AREA(A, f, tf);
            if (!(F_C0(f, tf) == c && THREAD_T0(tf) == t))
                for (i = 0; i < ND_ND; i++) A[i] = -A[i];

            if (BOUNDARY_FACE_THREAD_P(tf))
                qf = (q == Q_K && THREAD_TYPE(tf) == THREAD_F_WALL) ? 0.0 : qc;
            else
                qf = 0.5*(qval(F_C0(f, tf), THREAD_T0(tf), q) +
                          qval(F_C1(f, tf), THREAD_T1(tf), q));

            for (i = 0; i < ND_ND; i++) g[i] += (qf - qc)*A[i];
        }

        for (i = 0; i < ND_ND; i++) g[i] /= MAX(vol, SMALL1);
    }
}

/* (1/T_L) dT_L/dx_i */
static void grad_ln_TL(cell_t c, Thread *t, real g[ND_ND])
{
    int i;
    if (is_k_omega(t))
    {
        real omega = MAX(C_O(c,t), SMALL1);
        real gO[ND_ND];
        get_grad(c, t, Q_O, gO);
        for (i = 0; i < ND_ND; i++) g[i] = -gO[i]/omega;
    }
    else
    {
        real k   = MAX(C_K(c,t), SMALL1);
        real eps = MAX(C_D(c,t), SMALL1);
        real gK[ND_ND], gD[ND_ND];
        get_grad(c, t, Q_K, gK);
        get_grad(c, t, Q_D, gD);
        for (i = 0; i < ND_ND; i++) g[i] = gK[i]/k - gD[i]/eps;
    }
}

/* ---------------- particle properties ------------------------------ */
static real cunningham(real P_abs_Pa, real dp_m)
{
    real Pd = (P_abs_Pa*76.0/101325.0)*(dp_m*1.0e6);   /* cmHg * um */
    return 1.0 + (2.0/Pd)*(6.32 + 2.01*exp(-0.1095*Pd));
}

static real p_abs(cell_t c, Thread *t)
{
    return MAX(C_P(c,t) + RP_Get_Real("operating-pressure"), 100.0);
}

static real tau_particle(Tracked_Particle *p, cell_t c, Thread *t)
{
    real dp = P_DIAM(p);
    return P_RHO(p)*dp*dp*cunningham(p_abs(c,t), dp)/(18.0*C_MU_L(c,t));
}

static real slip_speed(Tracked_Particle *p, cell_t c, Thread *t)
{
    int i;
    real u[ND_ND], s2 = 0.0;
    u[0] = C_U(c,t);
    u[1] = C_V(c,t);
#if RP_3D
    u[2] = C_W(c,t);
#endif
    for (i = 0; i < ND_ND; i++)
    {
        real s = u[i] + UPRIME(p,i) - P_VEL(p)[i];
        s2 += s*s;
    }
    return sqrt(s2);
}

static real f_Re(real Re)
{
    if (Re <= 1.0)   return 1.0;
    if (Re <= 800.0) return 1.0 + 0.15*pow(Re, 0.687);
    return 1.0 + 0.158*pow(Re, 2.0/3.0);
}

/* ------------------------------------------------------------------ */
DEFINE_DPM_SCALAR_UPDATE(drw_update, c, t, initialize, p)
{
    int i, new_eddy = 0;
    real k     = MAX(C_K(c,t), 0.0);
    real eps   = dissipation(c, t);
    real TL    = C_TL*k/(eps + SMALL1);
    real Te    = 2.0*TL;
    real Le    = pow(CMU,0.75)*pow(k,1.5)/(eps + SMALL1);
    real sigma = URMS_FACTOR*sqrt(2.0*k/3.0);
    real taup  = tau_particle(p, c, t);
    real Stk   = taup/(TL + SMALL1);

    if (initialize)
    {
        new_eddy = 1;
    }
    else
    {
        real dt  = P_DT(p);
        real FIC = 1.0/(1.0 + pow(Stk, STK_EXP));
        real gK[ND_ND], gL[ND_ND];
        real slip, arg, tcross, tint;
        int lost = 1;

        AGE(p) += dt;

        /* Eq. (27) drift */
        get_grad(c, t, Q_K, gK);          /* sigma dsigma/dx = (c^2/3) dk/dx */
        grad_ln_TL(c, t, gL);             /* (1/T_L) dT_L/dx               */
        for (i = 0; i < ND_ND; i++)
            DRIFT(p,i) += FIC*( URMS_FACTOR*URMS_FACTOR/3.0*gK[i]
                              - sigma*sigma*gL[i] )*dt;

        /* eddy interaction time */
        slip   = slip_speed(p, c, t);
        arg    = 1.0 - Le/(taup*slip + SMALL1);
        tcross = (arg > 0.0) ? -taup*log(arg) : BIG_TIME;
        tint   = MIN(Te, tcross);
        if (AGE(p) >= tint) new_eddy = 1;

        /* particle arriving from another partition with zeroed user reals */
        for (i = 0; i < ND_ND; i++)
            if (GRAND(p,i) != 0.0) lost = 0;
        if (lost) new_eddy = 1;
    }

    if (new_eddy)
    {
        AGE(p) = 0.0;
        for (i = 0; i < ND_ND; i++)
        {
            GRAND(p,i) = dpm_gauss_random(p);
            DRIFT(p,i) = 0.0;
        }
    }

    for (i = 0; i < ND_ND; i++)
        UPRIME(p,i) = sigma*GRAND(p,i) + DRIFT(p,i);
}

/* ------------------------------------------------------------------ */
DEFINE_DPM_DRAG(drw_drag, Re, p)
{
    cell_t  c = RP_CELL(&(p->cCell));
    Thread *t = RP_THREAD(&(p->cCell));
    real Rep  = C_R(c,t)*P_DIAM(p)*slip_speed(p, c, t)/C_MU_L(c,t);
    return 18.0*f_Re(Rep)/cunningham(p_abs(c,t), P_DIAM(p));
}

DEFINE_DPM_BODY_FORCE(drw_body_force, p, i)
{
    cell_t  c = RP_CELL(&(p->cCell));
    Thread *t = RP_THREAD(&(p->cCell));
    real Rep  = C_R(c,t)*P_DIAM(p)*slip_speed(p, c, t)/C_MU_L(c,t);
    return f_Re(Rep)*UPRIME(p,i)/tau_particle(p, c, t);
}