#ifndef EIGEN_STUB_H
#define EIGEN_STUB_H
#include <cmath>

/* The few 4x4 types and the one decomposition distAngsd needs. */
struct Matrix4d {
    double d[4][4];
    double &operator()(int i, int j) { return d[i][j]; }
    double operator()(int i, int j) const { return d[i][j]; }
};

struct Vector4d {
    double d[4];
    double &operator()(int i) { return d[i]; }
    double operator()(int i) const { return d[i]; }
    double &operator[](int i) { return d[i]; }
};

/* Q = V diag(val) Vinv for a time-reversible rate matrix (pi_i Q_ij = pi_j Q_ji),
   where all pi_i > 0. S = D^1/2 Q D^-1/2 with D = diag(pi) is then symmetric and is
   diagonalized with Jacobi rotations, so the eigenvalues are always real.
   Returns 0 on success. */
static inline int eigen_reversible(const Matrix4d &Q, const Vector4d &pi,
                                   Vector4d &val, Matrix4d &V, Matrix4d &Vinv)
{
    double S[4][4], U[4][4], s[4];
    for (int i = 0; i < 4; i++) {
        if (!(pi(i) > 0)) return 1;
        s[i] = sqrt(pi(i));
    }
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) {
            S[i][j] = 0.5 * (s[i] * Q(i,j) / s[j] + s[j] * Q(j,i) / s[i]);
            U[i][j] = i == j;
        }
    for (int sweep = 0; ; sweep++) {
        double off = 0, all = 0;
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 4; j++) {
                all += S[i][j] * S[i][j];
                if (i != j) off += S[i][j] * S[i][j];
            }
        if (off <= 1e-32 * all) break;
        if (sweep == 50 || off != off) return 1;
        for (int p = 0; p < 3; p++)
            for (int q = p + 1; q < 4; q++) {
                if (S[p][q] == 0) continue;
                double theta = (S[q][q] - S[p][p]) / (2 * S[p][q]);
                double t = (theta < 0 ? -1.0 : 1.0) / (fabs(theta) + sqrt(theta * theta + 1));
                double c = 1 / sqrt(t * t + 1), z = t * c;
                for (int k = 0; k < 4; k++) {
                    double a = S[k][p], b = S[k][q];
                    S[k][p] = c * a - z * b; S[k][q] = z * a + c * b;
                }
                for (int k = 0; k < 4; k++) {
                    double a = S[p][k], b = S[q][k];
                    S[p][k] = c * a - z * b; S[q][k] = z * a + c * b;
                    a = U[k][p]; b = U[k][q];
                    U[k][p] = c * a - z * b; U[k][q] = z * a + c * b;
                }
                S[p][q] = S[q][p] = 0; /* exactly zero apart from rounding */
            }
    }
    for (int k = 0; k < 4; k++) {
        val(k) = S[k][k];
        for (int i = 0; i < 4; i++) {
            V(i,k) = U[i][k] / s[i];
            Vinv(k,i) = U[i][k] * s[i];
        }
    }
    return 0;
}
#endif
