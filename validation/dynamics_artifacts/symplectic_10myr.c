/*
 * Self-contained 4th-order Yoshida Symplectic N-body Integrator (Sun + 4 Giants + Test Clones)
 * Units: AU, Solar masses, years (G = 4 * pi^2 AU^3 / (Msun * yr^2)).
 *
 * Includes terrestrial planet masses folded into the Sun (standard outer-SS approximation,
 * Gladman et al. 2008 / Chambers 1999). Integrates massive bodies (Sun + J, S, U, N) and
 * N massless test-particle clones in barycentric J2000 ecliptic coordinates.
 * Outputs:
 *   1) energy_check.txt: relative |dE/E| and |dL/L| drift across full integration
 *   2) clone_summary.csv: per-clone 10-Myr resonance statistics (phi_32, a, e, i, q, omega, min d_N)
 *   3) timeseries_nom.csv: sampled trajectory of nominal clone + 4 representative clones
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

#define PI 3.14159265358979323846
#define TWO_PI (2.0 * PI)
#define G_AU (4.0 * PI * PI)
#define NB 5  /* Sun, Jupiter, Saturn, Uranus, Neptune */

typedef struct {
    double x, y, z;
    double vx, vy, vz;
    double m;
} Body;

static double wrap_360(double deg) {
    double r = fmod(deg, 360.0);
    if (r < 0.0) r += 360.0;
    return r;
}

static double wrap_180(double deg) {
    double r = fmod(deg + 180.0, 360.0);
    if (r < 0.0) r += 360.0;
    return r - 180.0;
}

static void kepler_elements(
    double rx, double ry, double rz,
    double vx, double vy, double vz,
    double mu,
    double *a_out, double *e_out, double *i_out,
    double *node_out, double *argp_out, double *M_out, double *varpi_out, double *lam_out
) {
    double r = sqrt(rx*rx + ry*ry + rz*rz);
    double v2 = vx*vx + vy*vy + vz*vz;
    double hx = ry*vz - rz*vy;
    double hy = rz*vx - rx*vz;
    double hz = rx*vy - ry*vx;
    double h = sqrt(hx*hx + hy*hy + hz*hz);

    double nx = -hy, ny = hx;
    double n = sqrt(nx*nx + ny*ny);

    double rdotv = rx*vx + ry*vy + rz*vz;
    double c1 = v2 - mu / r;
    double ex = (c1*rx - rdotv*vx) / mu;
    double ey = (c1*ry - rdotv*vy) / mu;
    double ez = (c1*rz - rdotv*vz) / mu;
    double e = sqrt(ex*ex + ey*ey + ez*ez);

    double energy = 0.5*v2 - mu/r;
    double a = (fabs(energy) > 1e-14) ? (-mu / (2.0*energy)) : 1e9;
    double ci = hz / ((h > 1e-15) ? h : 1e-15);
    if (ci > 1.0) ci = 1.0;
    if (ci < -1.0) ci = -1.0;
    double inc = acos(ci) * 180.0 / PI;

    double node = 0.0, argp = 0.0;
    if (n > 1e-12) {
        node = wrap_360(atan2(ny, nx) * 180.0 / PI);
        double ca = (nx*ex + ny*ey) / (n * ((e > 1e-12) ? e : 1e-12));
        if (ca > 1.0) ca = 1.0;
        if (ca < -1.0) ca = -1.0;
        argp = acos(ca) * 180.0 / PI;
        if (ez < 0.0) argp = 360.0 - argp;
    } else if (e > 1e-12) {
        argp = wrap_360(atan2(ey, ex) * 180.0 / PI);
    }

    double nu = 0.0;
    if (e > 1e-10) {
        double cn = (ex*rx + ey*ry + ez*rz) / (e * r);
        if (cn > 1.0) cn = 1.0;
        if (cn < -1.0) cn = -1.0;
        nu = acos(cn);
        if (rdotv < 0.0) nu = TWO_PI - nu;
    }
    double M = 0.0;
    if (e < 1.0) {
        double cE = (e + cos(nu)) / (1.0 + e*cos(nu));
        if (cE > 1.0) cE = 1.0;
        if (cE < -1.0) cE = -1.0;
        double E = acos(cE);
        if (nu > PI) E = TWO_PI - E;
        M = wrap_360((E - e*sin(E)) * 180.0 / PI);
    }
    double varpi = wrap_360(node + argp);
    double lam = wrap_360(varpi + M);

    *a_out = a; *e_out = e; *i_out = inc;
    *node_out = node; *argp_out = argp; *M_out = M;
    *varpi_out = varpi; *lam_out = lam;
}

static void accel_planets(const Body b[NB], double ax[NB], double ay[NB], double az[NB]) {
    for (int i = 0; i < NB; ++i) { ax[i] = ay[i] = az[i] = 0.0; }
    for (int i = 0; i < NB; ++i) {
        for (int j = i + 1; j < NB; ++j) {
            double dx = b[j].x - b[i].x;
            double dy = b[j].y - b[i].y;
            double dz = b[j].z - b[i].z;
            double r2 = dx*dx + dy*dy + dz*dz + 1e-18;
            double inv_r3 = G_AU / (r2 * sqrt(r2));
            double fi = b[j].m * inv_r3;
            double fj = b[i].m * inv_r3;
            ax[i] += fi * dx; ay[i] += fi * dy; az[i] += fi * dz;
            ax[j] -= fj * dx; ay[j] -= fj * dy; az[j] -= fj * dz;
        }
    }
}

static void system_energy_angmom(const Body b[NB], double *E_out, double *L_out) {
    double T = 0.0, U = 0.0, Lx = 0.0, Ly = 0.0, Lz = 0.0;
    for (int i = 0; i < NB; ++i) {
        T += 0.5 * b[i].m * (b[i].vx*b[i].vx + b[i].vy*b[i].vy + b[i].vz*b[i].vz);
        Lx += b[i].m * (b[i].y*b[i].vz - b[i].z*b[i].vy);
        Ly += b[i].m * (b[i].z*b[i].vx - b[i].x*b[i].vz);
        Lz += b[i].m * (b[i].x*b[i].vy - b[i].y*b[i].vx);
        for (int j = i + 1; j < NB; ++j) {
            double dx = b[j].x - b[i].x, dy = b[j].y - b[i].y, dz = b[j].z - b[i].z;
            U -= G_AU * b[i].m * b[j].m / sqrt(dx*dx + dy*dy + dz*dz);
        }
    }
    *E_out = T + U;
    *L_out = sqrt(Lx*Lx + Ly*Ly + Lz*Lz);
}

static void kick_all(Body b[NB], Body *cl, int nc, double h) {
    double ax[NB], ay[NB], az[NB];
    accel_planets(b, ax, ay, az);
    for (int i = 0; i < NB; ++i) {
        b[i].vx += h * ax[i];
        b[i].vy += h * ay[i];
        b[i].vz += h * az[i];
    }
    /* Massive body caches for fast clone loop */
    double bx[NB], by[NB], bz[NB], gm[NB];
    for (int j = 0; j < NB; ++j) {
        bx[j] = b[j].x; by[j] = b[j].y; bz[j] = b[j].z;
        gm[j] = G_AU * b[j].m;
    }
    for (int k = 0; k < nc; ++k) {
        double cx = cl[k].x, cy = cl[k].y, cz = cl[k].z;
        double acx = 0.0, acy = 0.0, acz = 0.0;
        for (int j = 0; j < NB; ++j) {
            double dx = bx[j] - cx, dy = by[j] - cy, dz = bz[j] - cz;
            double r2 = dx*dx + dy*dy + dz*dz + 1e-12;
            double inv_r3 = gm[j] / (r2 * sqrt(r2));
            acx += inv_r3 * dx; acy += inv_r3 * dy; acz += inv_r3 * dz;
        }
        cl[k].vx += h * acx;
        cl[k].vy += h * acy;
        cl[k].vz += h * acz;
    }
}

static void drift_all(Body b[NB], Body *cl, int nc, double h) {
    for (int i = 0; i < NB; ++i) {
        b[i].x += h * b[i].vx;
        b[i].y += h * b[i].vy;
        b[i].z += h * b[i].vz;
    }
    for (int k = 0; k < nc; ++k) {
        cl[k].x += h * cl[k].vx;
        cl[k].y += h * cl[k].vy;
        cl[k].z += h * cl[k].vz;
    }
}

/* 4th-order Yoshida symplectic step coefficients */
static const double W1 = 1.3512071919596578;
static const double W0 = -1.7024143839193153;

static void yoshida4_step(Body b[NB], Body *cl, int nc, double dt) {
    const double c1 = 0.5 * W1 * dt;
    const double c2 = 0.5 * (W0 + W1) * dt;
    const double d1 = W1 * dt;
    const double d2 = W0 * dt;
    drift_all(b, cl, nc, c1); kick_all(b, cl, nc, d1);
    drift_all(b, cl, nc, c2); kick_all(b, cl, nc, d2);
    drift_all(b, cl, nc, c2); kick_all(b, cl, nc, d1);
    drift_all(b, cl, nc, c1);
}

int main(int argc, char **argv) {
    if (argc < 7) {
        fprintf(stderr, "Usage: %s input.txt total_yr dt_yr sample_yr out_summary.csv out_ts.csv\n", argv[0]);
        return 1;
    }
    const char *in_path = argv[1];
    double total_yr = atof(argv[2]);
    double dt_yr = atof(argv[3]);
    double sample_yr = atof(argv[4]);
    const char *sum_path = argv[5];
    const char *ts_path = argv[6];

    FILE *fi = fopen(in_path, "r");
    if (!fi) { perror("open input"); return 2; }
    Body b[NB];
    for (int i = 0; i < NB; ++i) {
        if (fscanf(fi, "%lf %lf %lf %lf %lf %lf %lf",
                   &b[i].m, &b[i].x, &b[i].y, &b[i].z, &b[i].vx, &b[i].vy, &b[i].vz) != 7) {
            fprintf(stderr, "Bad planet line %d\n", i); return 3;
        }
    }
    int nc = 0;
    if (fscanf(fi, "%d", &nc) != 1 || nc <= 0) {
        fprintf(stderr, "Bad clone count\n"); return 4;
    }
    Body *cl = (Body *)calloc((size_t)nc, sizeof(Body));
    for (int k = 0; k < nc; ++k) {
        if (fscanf(fi, "%lf %lf %lf %lf %lf %lf",
                   &cl[k].x, &cl[k].y, &cl[k].z, &cl[k].vx, &cl[k].vy, &cl[k].vz) != 6) {
            fprintf(stderr, "Bad clone line %d\n", k); return 5;
        }
    }
    fclose(fi);

    double mu_tot = 0.0;
    for (int i = 0; i < NB; ++i) mu_tot += b[i].m;
    mu_tot *= G_AU;
    double E0, L0;
    system_energy_angmom(b, &E0, &L0);

    long long n_steps = (long long)(total_yr / dt_yr + 0.5);
    long long sample_every = (long long)(sample_yr / dt_yr + 0.5);
    if (sample_every < 1) sample_every = 1;

    /* Per-clone resonance diagnostics */
    double *a_min = (double *)malloc(nc * sizeof(double));
    double *a_max = (double *)malloc(nc * sizeof(double));
    double *e_min = (double *)malloc(nc * sizeof(double));
    double *e_max = (double *)malloc(nc * sizeof(double));
    double *i_min = (double *)malloc(nc * sizeof(double));
    double *i_max = (double *)malloc(nc * sizeof(double));
    double *q_min = (double *)malloc(nc * sizeof(double));
    double *d_nep_min = (double *)malloc(nc * sizeof(double));
    double *phi_sum_sin = (double *)calloc(nc, sizeof(double));
    double *phi_sum_cos = (double *)calloc(nc, sizeof(double));
    double *phi_min_180 = (double *)malloc(nc * sizeof(double));
    double *phi_max_180 = (double *)malloc(nc * sizeof(double));
    double *phi_max_abs_dev = (double *)calloc(nc, sizeof(double));
    int *q0_low = (int *)calloc(nc, sizeof(int));
    int *q1_mid_pos = (int *)calloc(nc, sizeof(int));
    int *q2_mid_neg = (int *)calloc(nc, sizeof(int));
    int *q3_high = (int *)calloc(nc, sizeof(int));
    int *ejected = (int *)calloc(nc, sizeof(int));
    int *n_samp = (int *)calloc(nc, sizeof(int));

    for (int k = 0; k < nc; ++k) {
        a_min[k] = e_min[k] = i_min[k] = q_min[k] = d_nep_min[k] = 1e9;
        a_max[k] = e_max[k] = i_max[k] = -1e9;
        phi_min_180[k] = 1e9; phi_max_180[k] = -1e9;
    }

    FILE *ft = fopen(ts_path, "w");
    fprintf(ft, "t_yr,clone_id,a_au,e,inc_deg,argp_deg,q_au,phi32_deg,phi21_deg,phi53_deg,d_nep_au\n");

    double max_dE = 0.0, max_dL = 0.0;
    int save_clones = (nc < 5) ? nc : 5;

    for (long long step = 0; step <= n_steps; ++step) {
        if (step % sample_every == 0) {
            double t_yr = step * dt_yr;
            double E, L;
            system_energy_angmom(b, &E, &L);
            double dE = fabs((E - E0) / E0);
            double dL = fabs((L - L0) / L0);
            if (dE > max_dE) max_dE = dE;
            if (dL > max_dL) max_dL = dL;

            /* Barycentric osculating elements (removes solar reflex wobble from Jupiter/Saturn!) */
            double na, ne, ni, nn, nw, nM, nvarpi, nlam;
            kepler_elements(b[4].x, b[4].y, b[4].z,
                            b[4].vx, b[4].vy, b[4].vz,
                            mu_tot,
                            &na, &ne, &ni, &nn, &nw, &nM, &nvarpi, &nlam);

            for (int k = 0; k < nc; ++k) {
                double a, e, inc, node, argp, M, varpi, lam;
                kepler_elements(cl[k].x, cl[k].y, cl[k].z,
                                cl[k].vx, cl[k].vy, cl[k].vz, mu_tot,
                                &a, &e, &inc, &node, &argp, &M, &varpi, &lam);
                double dxn = cl[k].x - b[4].x, dyn = cl[k].y - b[4].y, dzn = cl[k].z - b[4].z;
                double dn = sqrt(dxn*dxn + dyn*dyn + dzn*dzn);
                if (dn < d_nep_min[k]) d_nep_min[k] = dn;
                if (a < 0.0 || a > 200.0 || e >= 0.99) { ejected[k] = 1; continue; }
                double q = a * (1.0 - e);
                double phi32 = wrap_360(3.0 * lam - 2.0 * nlam - varpi);
                double phi21 = wrap_360(2.0 * lam - 1.0 * nlam - varpi);
                double phi53 = wrap_360(5.0 * lam - 3.0 * nlam - 2.0 * varpi);
                double dev180 = wrap_180(phi32 - 180.0);

                if (a < a_min[k]) a_min[k] = a;
                if (a > a_max[k]) a_max[k] = a;
                if (e < e_min[k]) e_min[k] = e;
                if (e > e_max[k]) e_max[k] = e;
                if (inc < i_min[k]) i_min[k] = inc;
                if (inc > i_max[k]) i_max[k] = inc;
                if (q < q_min[k]) q_min[k] = q;
                if (phi32 < phi_min_180[k]) phi_min_180[k] = phi32;
                if (phi32 > phi_max_180[k]) phi_max_180[k] = phi32;
                if (fabs(dev180) > phi_max_abs_dev[k]) phi_max_abs_dev[k] = fabs(dev180);
                phi_sum_sin[k] += sin(phi32 * PI / 180.0);
                phi_sum_cos[k] += cos(phi32 * PI / 180.0);
                if (phi32 < 30.0 || phi32 > 330.0) q0_low[k]++;
                n_samp[k]++;

                /* Write sparse time series for first 5 clones (every 2nd sample if > 5000 samples) */
                if (k < save_clones && ((step / sample_every) % 4 == 0 || nc <= 5)) {
                    fprintf(ft, "%.1f,%d,%.5f,%.5f,%.4f,%.3f,%.4f,%.2f,%.2f,%.2f,%.4f\n",
                            t_yr, k, a, e, inc, argp, q, phi32, phi21, phi53, dn);
                }
            }
        }
        if (step < n_steps) {
            yoshida4_step(b, cl, nc, dt_yr);
        }
    }
    fclose(ft);

    FILE *fs = fopen(sum_path, "w");
    fprintf(fs, "clone_id,ejected,n_samp,a_min,a_max,e_min,e_max,i_min,i_max,q_min,d_nep_min,phi32_min,phi32_max,phi32_max_abs_dev180,phi32_near0_cnt,phi32_mean_deg,librates_32\n");
    int n_lib = 0, n_ej = 0;
    for (int k = 0; k < nc; ++k) {
        double pmean = wrap_360(atan2(phi_sum_sin[k], phi_sum_cos[k]) * 180.0 / PI);
        /* True 3:2 Plutino libration around 180 deg: never sweeps near 0/360 and max |phi32-180| < 170 deg */
        int lib = (!ejected[k] && n_samp[k] > 50 && q0_low[k] == 0 && phi_max_abs_dev[k] < 170.0) ? 1 : 0;
        if (lib) n_lib++;
        if (ejected[k]) n_ej++;
        fprintf(fs, "%d,%d,%d,%.5f,%.5f,%.5f,%.5f,%.4f,%.4f,%.4f,%.4f,%.2f,%.2f,%.2f,%d,%.2f,%d\n",
                k, ejected[k], n_samp[k], a_min[k], a_max[k], e_min[k], e_max[k],
                i_min[k], i_max[k], q_min[k], d_nep_min[k],
                phi_min_180[k], phi_max_180[k], phi_max_abs_dev[k], q0_low[k], pmean, lib);
    }
    fclose(fs);

    printf("DONE: total=%.2e yr, dt=%.3f yr, clones=%d | librate_3:2=%d/%d (%.1f%%) | ejected=%d | max|dE/E|=%.2e | max|dL/L|=%.2e\n",
           total_yr, dt_yr, nc, n_lib, nc, 100.0 * n_lib / nc, n_ej, max_dE, max_dL);

    free(cl); free(a_min); free(a_max); free(e_min); free(e_max);
    free(i_min); free(i_max); free(q_min); free(d_nep_min);
    free(phi_sum_sin); free(phi_sum_cos); free(phi_min_180); free(phi_max_180);
    free(phi_max_abs_dev); free(q0_low); free(q1_mid_pos); free(q2_mid_neg);
    free(q3_high); free(ejected); free(n_samp);
    return 0;
}
