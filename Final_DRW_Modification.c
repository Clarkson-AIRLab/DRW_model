/***********************************************************************
UDF for implementing the Discrete Random Walk model
The Clarkson University
Aerosol and Intrumentation Lab
Mechanical & Aerospace Engg
Author: Sreekesh Kookkal
Advisor: Dr. Suresh Dhaniyala
Original: May 2022 || Modified Nov 2025

DRW UDF for ANSYS Fluent Works for 2024 R2
finite-inertia coefficient  FIC = 1/(1 + Stk^(3/4))
Works with k-omega (SST, standard) and k-epsilon models.

Fluent setup:
   - Turbulent Dispersion = None
   - DPM > UDF > User Variables: Number of Scalars = 12
   - Scalar Update: drw_update   Body Force: drw_body_force
   - Drag law (injection): drw_drag
   - DPM boundary condition on EVERY wall zone : user_defined -> drw_wall_trap
     DPM boundary condition on the outlet zone : user_defined -> drw_outlet_escape

Number of tries (N_TRIES below):
   Execute on-demand  drw_run_tries      (resets counters, tracks N_TRIES times)
   Execute on-demand  drw_write_results  (writes drw_penetration.txt)
   Each try uses new random numbers. The table sums all tries.
************************************************************************/
#include "udf.h"
#include "dpm.h"

/* ---------------- number of tries ---------------------------------- */
#define N_TRIES      10
#define TRACK_CMD    "/solve/dpm-update"   /* TUI command that tracks all injections once */

/* ---------------- penetration table -------------------------------- */
#define DMIN         1.0e-9   /* m  */
#define DMAX         100.0e-6 /* m  */
#define NBINS        500      /* 100 bins per decade */
#define OUT_FILE     "drw_penetration.txt"

#define STK_EXP      0.75     /* FIC = 1/(1 + Stk^STK_EXP) */
#define CMU          0.09
#define C_TL         0.15
#define URMS_FACTOR  0.8      /* 1.0 = sqrt(2k/3) as in Mofakham & Ahmadi */
#define SMALL1       1.0e-19
#define BIG_TIME     1.0e10

/* per-particle storage: 12 user reals */
#define AGE(p)        P_USER_REAL(p,0)
#define GRAND(p,i)    P_USER_REAL(p,1+(i))
#define DRIFT(p,i)    P_USER_REAL(p,4+(i))
#define UPRIME(p,i)   P_USER_REAL(p,7+(i))
#define RNG_HI(p)     P_USER_REAL(p,10)   /* random-number state, upper 16 bits */
#define RNG_LO(p)     P_USER_REAL(p,11)   /* random-number state, lower 16 bits */

/* ---------------- random numbers for independent tries ------------- */
/* Each particle gets its own seed from a running counter, the compute
   node, its start position and diameter. Identical copies of an
   injection therefore get different random sequences (= separate tries),
   and so does every new tracking pass.                                 */
static unsigned int inj_counter = 0;

static unsigned int mix32(unsigned int h)
{
    h ^= h >> 16;  h *= 0x7feb352dU;
    h ^= h >> 15;  h *= 0x846ca68bU;
    h ^= h >> 16;
    return h;
}

static unsigned int real_bits(real x, real scale)
{
    return (unsigned int)fmod(fabs((double)x)*scale, 4294967295.0);
}

static void rng_seed(Tracked_Particle *p)
{
    unsigned int s, node = 0;
#if RP_NODE
    node = (unsigned int)myid;
#endif
    s = mix32(inj_counter++ ^ 0x9E3779B9U);
    s = mix32(s ^ (node*2654435761U));
    s = mix32(s ^ real_bits(P_POS(p)[0], 1.0e9));
    s = mix32(s ^ real_bits(P_POS(p)[1], 1.0e9));
#if RP_3D
    s = mix32(s ^ real_bits(P_POS(p)[2], 1.0e9));
#endif
    s = mix32(s ^ real_bits(P_DIAM(p), 1.0e12));
    if (s == 0) s = 0x2545F491U;
    RNG_HI(p) = (real)(s >> 16);
    RNG_LO(p) = (real)(s & 0xFFFFU);
}

static real rng_uniform(unsigned int *s)          /* in (0,1) */
{
    unsigned int x = *s;
    x ^= x << 13;  x ^= x >> 17;  x ^= x << 5;
    *s = x;
    return ((double)x + 1.0)/4294967297.0;
}

static real rng_gauss(Tracked_Particle *p)        /* N(0,1), Box-Muller */
{
    unsigned int s = ((unsigned int)RNG_HI(p) << 16) | (unsigned int)RNG_LO(p);
    real u1, u2;
    if (s == 0) { rng_seed(p); s = ((unsigned int)RNG_HI(p) << 16) | (unsigned int)RNG_LO(p); }
    u1 = rng_uniform(&s);
    u2 = rng_uniform(&s);
    RNG_HI(p) = (real)(s >> 16);
    RNG_LO(p) = (real)(s & 0xFFFFU);
    return sqrt(-2.0*log(u1))*cos(2.0*3.14159265358979*u2);
}

/* ---------------- counters (summed over all tries) ----------------- */
static double inj_n[NBINS], inj_w[NBINS], inj_d[NBINS];
static double dep_n[NBINS], dep_w[NBINS];
static double esc_n[NBINS], esc_w[NBINS];

static int dbin(real d)
{
    int b;
    if (d <= DMIN || d >= DMAX) return -1;
    b = (int)(NBINS*log(d/DMIN)/log(DMAX/DMIN));
    return (b >= 0 && b < NBINS) ? b : -1;
}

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
        int b = dbin(P_DIAM(p));
        rng_seed(p);
        if (b >= 0)
        {
            inj_n[b] += 1.0;
            inj_w[b] += P_FLOW_RATE(p);
            inj_d[b] += P_DIAM(p);
        }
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
            GRAND(p,i) = rng_gauss(p);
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
/* ------------------------------------------------------------------ */
/* Wall: particle deposits (trapped) and is counted                    */
DEFINE_DPM_BC(drw_wall_trap, p, t, f, f_normal, dim)
{
    int b = dbin(P_DIAM(p));
    if (b >= 0)
    {
        dep_n[b] += 1.0;
        dep_w[b] += P_FLOW_RATE(p);
    }
    return PATH_END;
}

/* Outlet: particle escapes (penetrates) and is counted                */
DEFINE_DPM_BC(drw_outlet_escape, p, t, f, f_normal, dim)
{
    int b = dbin(P_DIAM(p));
    if (b >= 0)
    {
        esc_n[b] += 1.0;
        esc_w[b] += P_FLOW_RATE(p);
    }
    return PATH_END;
}

/* ------------------------------------------------------------------ */
/* Reset the counters, then track all injections N_TRIES times.        */
/* The random-number counter is NOT reset, so every try is different.  */
DEFINE_ON_DEMAND(drw_run_tries)
{
#if !RP_HOST
    int b;
    for (b = 0; b < NBINS; b++)
    {
        inj_n[b] = inj_w[b] = inj_d[b] = 0.0;
        dep_n[b] = dep_w[b] = 0.0;
        esc_n[b] = esc_w[b] = 0.0;
    }
#endif
#if !RP_NODE
    {
        int n;
        char cmd[256];
        sprintf(cmd, "(ti-menu-load-string \"%s\")", TRACK_CMD);
        for (n = 0; n < N_TRIES; n++)
            CX_Interpret_String(cmd);
    }
#endif
}

/* ------------------------------------------------------------------ */
/* Sum over tries and compute nodes, write the penetration table.      */
DEFINE_ON_DEMAND(drw_write_results)
{
#if !RP_HOST
    int b;
    double In[NBINS], Iw[NBINS], Id[NBINS];
    double Dn[NBINS], Dw[NBINS], En[NBINS], Ew[NBINS];

    for (b = 0; b < NBINS; b++)
    {
        In[b] = inj_n[b]; Iw[b] = inj_w[b]; Id[b] = inj_d[b];
        Dn[b] = dep_n[b]; Dw[b] = dep_w[b];
        En[b] = esc_n[b]; Ew[b] = esc_w[b];
#if RP_NODE
        In[b] = PRF_GRSUM1(In[b]); Iw[b] = PRF_GRSUM1(Iw[b]);
        Id[b] = PRF_GRSUM1(Id[b]);
        Dn[b] = PRF_GRSUM1(Dn[b]); Dw[b] = PRF_GRSUM1(Dw[b]);
        En[b] = PRF_GRSUM1(En[b]); Ew[b] = PRF_GRSUM1(Ew[b]);
#endif
    }

#if RP_NODE
    if (!I_AM_NODE_ZERO_P) return;
#endif
    {
        FILE *fp = fopen(OUT_FILE, "w");
        if (fp == NULL) return;

        fprintf(fp, "# DRW penetration, %d tries, FIC = 1/(1+Stk^%.2f)\n",
                N_TRIES, STK_EXP);
        fprintf(fp, "# P_count = N_esc/N_inj ; P_mass = flow-rate weighted ; "
                    "SE = binomial standard error\n");
        fprintf(fp, "# d_mean[m]\tN_inj\tN_dep\tN_esc\tN_other"
                    "\tP_count\tSE\tP_mass\n");
        for (b = 0; b < NBINS; b++)
        {
            double Pc, Pm, SE;
            if (In[b] < 0.5) continue;
            Pc = En[b]/In[b];
            Pm = (Iw[b] > 0.0) ? Ew[b]/Iw[b] : Pc;
            SE = sqrt(MAX(Pc*(1.0 - Pc), 0.0)/In[b]);
            fprintf(fp, "%.4e\t%.0f\t%.0f\t%.0f\t%.0f\t%.5f\t%.5f\t%.5f\n",
                    Id[b]/In[b], In[b], Dn[b], En[b],
                    In[b] - Dn[b] - En[b], Pc, SE, Pm);
        }
        fclose(fp);
    }
#endif
}
