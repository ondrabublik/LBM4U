// Tests of the orientation resolved fibres (problemID 43): the geodesic orientation grid and its rotation operator
// (OrientationGrid, 0D) and the block BlockFreeSurfaceEulerFiberODFLBM on a mesh.

#include "TestFramework.h"
#include "TestCase.h"
#include "../OrientationGrid.h"
#include <iostream>
#include <random>

using namespace std;

namespace {
	const double PI = 3.14159265358979323846;

	void report(const string& what, double value) {
		cout << "       " << what << " = " << value << endl;
	}

	// right hand side of the Folgar-Tucker equation with the exact A4 of the distribution N
	void folgarTucker(const OrientationGrid& g, const double* N, const double L[9], double CI, double dA[6]) {
		double A[6], A4[15];
		g.moments(N, A);
		g.moments4(N, A4);
		double Af[9] = { A[0], A[3], A[4], A[3], A[1], A[5], A[4], A[5], A[2] };
		double D[9], W[9];
		for (int i = 0; i < 3; i++) {
			for (int j = 0; j < 3; j++) {
				D[3 * i + j] = (L[3 * i + j] + L[3 * j + i]) / 2;
				W[3 * i + j] = (L[3 * i + j] - L[3 * j + i]) / 2;
			}
		}
		double Ds[6] = { D[0], D[4], D[8], D[1], D[2], D[5] };
		double A4D[6];
		OrientationGrid::contract4(A4, Ds, A4D);
		double DD = 0;
		for (int k = 0; k < 9; k++) {
			DD += D[k] * D[k];
		}
		double gam = sqrt(2 * DD);
		const int I[6] = { 0, 1, 2, 0, 0, 1 }, J[6] = { 0, 1, 2, 1, 2, 2 };
		for (int m = 0; m < 6; m++) {
			int i = I[m], j = J[m];
			double s = 0;
			for (int k = 0; k < 3; k++) {
				s += W[3 * i + k] * Af[3 * k + j] - Af[3 * i + k] * W[3 * k + j];
				s += g.lambda * (D[3 * i + k] * Af[3 * k + j] + Af[3 * i + k] * D[3 * k + j]);
			}
			s -= 2 * g.lambda * A4D[m];
			s += 2 * CI * gam * ((i == j ? 1.0 : 0.0) - 3 * Af[3 * i + j]);
			dA[m] = s;
		}
	}

	double lambdaOf(double r) {
		return (r * r - 1) / (r * r + 1);
	}

	// steady state of the orientation in simple shear u_x = y (L_xy = 1) from the isotropic state
	array<double, 6> shearSteady(int s, int scheme, double r, double CI) {
		auto g = OrientationGrid::get(s, lambdaOf(r));
		vector<double> N(g->M);
		g->isotropic(1.0, N.data());
		double L[9] = { 0, 1, 0, 0, 0, 0, 0, 0, 0 };
		double gam = 1;
		for (int it = 0; it < 600; it++) {
			g->rotate(N.data(), L, CI * gam, 0.5, scheme, 0.5);
		}
		array<double, 6> A;
		g->moments(N.data(), A.data());
		return A;
	}
}

TEST(fiber_odf_grid_geometry) {
	const int expectM[5] = { 6, 21, 81, 321, 1281 };
	for (int s = 0; s <= 4; s++) {
		auto g = OrientationGrid::get(s, 0.8);
		CHECK(g->M == expectM[s]);
		CHECK((int)g->edges.size() == 15 * (1 << (2 * s)));
		double tot = 0;
		for (int k = 0; k < g->M; k++) {
			tot += g->area[k];
			CHECK(g->area[k] > 0);
		}
		CHECK_NEAR(tot, 2 * PI, 1e-12);
		vector<double> N(g->M);
		g->isotropic(3.0, N.data());
		double A[6];
		g->moments(N.data(), A);
		CHECK_NEAR(A[0], 1.0 / 3, 1e-14);
		CHECK_NEAR(A[1], 1.0 / 3, 1e-14);
		CHECK_NEAR(A[2], 1.0 / 3, 1e-14);
		CHECK_NEAR(A[3], 0, 1e-14);
		CHECK_NEAR(A[4], 0, 1e-14);
		CHECK_NEAR(A[5], 0, 1e-14);
		// the edge normal is tangent at the edge midpoint (nu . q = 0): beta is then exactly W + lambda D
		if (s >= 1) { // axes are vertices
			int kx = g->nearest(1, 0, 0);
			CHECK_NEAR(fabs(g->p[3 * kx]), 1, 1e-14);
			int kz = g->nearest(0, 0, 1);
			CHECK_NEAR(g->p[3 * kz + 2], 1, 1e-14);
		}
	}
}

TEST(fiber_odf_rotation_conserves_and_keeps_uniform) {
	mt19937 rng(5);
	uniform_real_distribution<double> u(-1, 1);
	for (int scheme = 0; scheme <= 1; scheme++) {
		auto g = OrientationGrid::get(2, lambdaOf(10));
		vector<double> N(g->M), dN(g->M), a(g->edges.size());
		for (int k = 0; k < g->M; k++) {
			N[k] = 1 + 0.5 * u(rng);
		}
		double L[9];
		for (int k = 0; k < 9; k++) {
			L[k] = u(rng);
		}
		g->edgeVelocities(L, a.data());
		g->rate(N.data(), a.data(), 0.03, scheme, dN.data());
		double sum = 0, mag = 0;
		for (int k = 0; k < g->M; k++) {
			sum += dN[k];
			mag += fabs(dN[k]);
		}
		CHECK_LT(fabs(sum), 1e-14 * mag);
		// rigid rotation (antisymmetric L) of the uniform distribution
		double W[9] = { 0, 0.3, -0.7, -0.3, 0, 0.2, 0.7, -0.2, 0 };
		g->isotropic(1.0, N.data());
		g->edgeVelocities(W, a.data());
		g->rate(N.data(), a.data(), 0, scheme, dN.data());
		double mx = 0;
		for (int k = 0; k < g->M; k++) {
			mx = max(mx, fabs(dN[k] / N[k]));
		}
		report("scheme " + to_string(scheme) + ": uniform distribution in a rigid rotation, max |dN/N|", mx);
		CHECK_LT(mx, 1e-12);
	}
}

TEST(fiber_odf_moments_follow_folgar_tucker) {
	// smooth Bingham distribution, r = 10, C_I = 0.02, random velocity gradient: d/dt sum N p p of the operator
	// against the Folgar-Tucker right hand side with the exact A4 of the same distribution
	mt19937 rng(11);
	uniform_real_distribution<double> u(-1, 1);
	double L[9];
	for (int k = 0; k < 9; k++) {
		L[k] = u(rng);
	}
	const double Atarget[6] = { 0.5, 0.3, 0.2, 0.1, -0.05, 0.04 };
	double err[2][5];
	for (int scheme = 0; scheme <= 1; scheme++) {
		for (int s = 1; s <= 4; s++) {
			auto g = OrientationGrid::get(s, lambdaOf(10));
			vector<double> N(g->M), dN(g->M), a(g->edges.size());
			g->bingham(Atarget, 1.0, N.data());
			double DD = 0;
			for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) {
				double d = (L[3 * i + j] + L[3 * j + i]) / 2;
				DD += d * d;
			}
			double CI = 0.02, Dr = CI * sqrt(2 * DD);
			g->edgeVelocities(L, a.data());
			g->rate(N.data(), a.data(), Dr, scheme, dN.data());
			double dAop[6], dAft[6];
			g->moments(dN.data(), dAop); // sum dN p p / sum dN is not wanted: use the raw sums
			const int I[6] = { 0, 1, 2, 0, 0, 1 }, J[6] = { 0, 1, 2, 1, 2, 2 };
			for (int m = 0; m < 6; m++) {
				double sm = 0;
				for (int k = 0; k < g->M; k++) {
					sm += dN[k] * g->p[3 * k + I[m]] * g->p[3 * k + J[m]];
				}
				dAop[m] = sm;
			}
			folgarTucker(*g, N.data(), L, CI, dAft);
			double e = 0, n = 0;
			for (int m = 0; m < 6; m++) {
				double f = m < 3 ? 1 : 2;
				e += f * (dAop[m] - dAft[m]) * (dAop[m] - dAft[m]);
				n += f * dAft[m] * dAft[m];
			}
			err[scheme][s] = sqrt(e / n);
			report(string(scheme ? "MUSCL" : "upwind") + " s = " + to_string(s) + ": relative error of dA/dt", err[scheme][s]);
		}
	}
	// upwind first order, MUSCL about second order
	CHECK_LT(err[0][4], 0.6 * err[0][3]);
	CHECK_LT(err[1][2], 0.1);
	CHECK_LT(err[1][4], 0.01);
	CHECK_LT(err[1][4], 0.25 * err[1][2]);
}

TEST(fiber_odf_shear_steady_state) {
	// prototype values (docs/math/model_vlakna_ODF.pdf, tab. 4): MUSCL s = 2, C_I = 0.01: A11 0.696, A12 0.071;
	// reference s = 4: 0.707, 0.065
	array<double, 6> A2 = shearSteady(2, 1, 10, 0.01);
	array<double, 6> A3 = shearSteady(3, 1, 10, 0.01);
	report("MUSCL s = 2: A11", A2[0]);
	report("MUSCL s = 2: A12", A2[3]);
	report("MUSCL s = 3: A11", A3[0]);
	report("MUSCL s = 3: A12", A3[3]);
	CHECK_NEAR(A2[0], 0.696, 0.01);
	CHECK_NEAR(A2[3], 0.071, 0.01);
	CHECK_NEAR(A3[0], 0.707, 0.01);
	CHECK_NEAR(A3[3], 0.065, 0.01);
	CHECK_NEAR(A2[0] + A2[1] + A2[2], 1, 1e-13);
}

TEST(fiber_odf_jeffery_period) {
	// fibres along y in the shear u_x = gamma y tumble on the Jeffery orbit in the x-y plane, <p_x^2> has the period
	// T / 2, T = 2 pi (r + 1/r) / gamma
	double r = 2, gam = 0.5;
	auto g = OrientationGrid::get(3, lambdaOf(r));
	vector<double> N(g->M, 0.0);
	N[g->nearest(0, 1, 0)] = 1;
	double L[9] = { 0, gam, 0, 0, 0, 0, 0, 0, 0 };
	double dt = 0.05;
	double T = 2 * PI * (r + 1 / r) / gam;
	vector<double> axx;
	int steps = (int)(1.6 * T / dt);
	for (int it = 0; it <= steps; it++) {
		double A[6];
		g->moments(N.data(), A);
		axx.push_back(A[0]);
		g->rotate(N.data(), L, 0, dt, 1, 0.5);
	}
	// maxima of A_xx (parabolic interpolation)
	vector<double> peaks;
	for (size_t i = 1; i + 1 < axx.size(); i++) {
		if (axx[i] > axx[i - 1] && axx[i] >= axx[i + 1] && axx[i] > 0.5) {
			double den = axx[i - 1] - 2 * axx[i] + axx[i + 1];
			double off = den != 0 ? 0.5 * (axx[i - 1] - axx[i + 1]) / den : 0;
			peaks.push_back((i + off) * dt);
		}
	}
	CHECK(peaks.size() >= 2);
	double period = 2 * (peaks[1] - peaks[0]);
	report("Jeffery period / analytical", period / T);
	CHECK_NEAR(period / T, 1, 0.03);
}

TEST(fiber_odf_positivity_and_bingham) {
	auto g = OrientationGrid::get(2, lambdaOf(5));
	const double At[6] = { 0.6, 0.25, 0.15, 0.1, 0.05, -0.03 };
	vector<double> N(g->M);
	g->bingham(At, 2.0, N.data());
	double A[6], c = 0;
	g->moments(N.data(), A);
	for (int k = 0; k < g->M; k++) {
		c += N[k];
		CHECK(N[k] > 0);
	}
	CHECK_NEAR(c, 2.0, 1e-13);
	for (int m = 0; m < 6; m++) {
		CHECK_NEAR(A[m], At[m], 1e-10);
	}
	// strongly aligned target is still positive
	const double Aal[6] = { 0.9, 0.06, 0.04, 0, 0, 0 };
	g->bingham(Aal, 1.0, N.data());
	g->moments(N.data(), A);
	CHECK_NEAR(A[0], 0.9, 1e-8);
	// 10^4 steps of a mixed flow: positive and conservative
	double L[9] = { 0.02, 0.01, -0.03, 0.04, -0.01, 0.0, 0.01, 0.02, -0.01 };
	double mn = 1;
	for (int it = 0; it < 10000; it++) {
		g->rotate(N.data(), L, 0.0, 1.0, 1, 0.5);
	}
	c = 0;
	for (int k = 0; k < g->M; k++) {
		c += N[k];
		mn = min(mn, N[k]);
	}
	report("smallest N_k after 10^4 steps", mn);
	CHECK_NEAR(c, 1.0, 1e-12);
	CHECK(mn > -1e-14);
}
