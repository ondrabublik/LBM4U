// Tests of the orientation resolved fibres (problemID 43, BlockFreeSurfaceEulerFiberODFLBM) on a mesh: settling with
// the mobility of every orientation, rotation in a Couette flow against the 0D operator, conservation with the free
// surface and on a refined mesh, the fibre stress. Lattice units equal physical units (latticeParams).

#include "TestFramework.h"
#include "TestCase.h"
#include "../OrientationGrid.h"
#include <iostream>

using namespace std;

namespace {
	const double PI = 3.14159265358979323846;
	typedef BlockFreeSurfaceEulerFiberODFLBM ODF;
	typedef array<double, 6> Sym;

	void report(const string& what, double value) {
		cout << "       " << what << " = " << value << endl;
	}

	string num(double v) {
		ostringstream os;
		os.precision(17);
		os << v;
		return os.str();
	}

	double lambdaOf(double r) {
		return (r * r - 1) / (r * r + 1);
	}

	Sym alignedA(double px, double py, double pz) {
		double n = sqrt(px * px + py * py + pz * pz);
		px /= n;
		py /= n;
		pz /= n;
		return { px * px, py * py, pz * pz, px * py, px * pz, py * pz };
	}

	void setFibres(CaseSpec& s, double d, double rhoP, double r, double diffusivity) {
		s.params["particleDiameter"] = num(d);
		s.params["particleDensity"] = num(rhoP);
		s.params["particleAspectRatio"] = num(r);
		s.params["particleDiffusivity"] = num(diffusivity);
		s.params["overpackDiffusivity"] = "0";
	}

	// closed box of nBi x nBj x nBk blocks of 8^3 cells full of liquid
	CaseSpec fibreBox(const string& name, int nBi, int nBj, int nBk, double nu) {
		CaseSpec s;
		s.name = name;
		s.nBi = nBi;
		s.nBj = nBj;
		s.nBk = nBk;
		s.params = latticeParams(43, 8, nu);
		s.flag = [](int, int, int) { return 1; };
		return s;
	}

	// Couette flow u = U z / 16 between a wall at z = 0 and the moving lid at z = 16, periodic in x and y
	CaseSpec fibreCouette(const string& name, double nu, double U) {
		CaseSpec s;
		s.name = name;
		s.octree = octreeBlocks(2, 1, 2, 0, [](int, int, int, int) { return false; });
		s.params = latticeParams(43, 8, nu);
		s.params["xPeriodicity"] = "1";
		s.params["yPeriodicity"] = "1";
		s.params["movingLidTop"] = "1";
		s.params["uwall"] = num(U);
		s.flagL = [](int, int, int, int) { return 1; };
		s.initL = [U](int l, int, int, int gk) {
			double z = (gk + 0.5) / (1 << l);
			return array<double, 4>{ 1, U * z / 16, 0, 0 };
		};
		return s;
	}

	bool liquidCell(BlockFreeSurface* b, int ind) {
		return !b->boundary[ind] && (b->flagMap[ind] == 1 || b->flagMap[ind] == 3);
	}

	// sum of all populations of the computed cells (number of fibres) and the centroid of the concentration
	// (cells of the level 0)
	array<double, 4> fibreMoments(Mesh& mesh) {
		array<double, 4> m = { 0, 0, 0, 0 };
		double pop = 0;
		for (int b = 0; b < mesh.nBlock; b++) {
			ODF* bl = (ODF*)mesh.blocks[mesh.blockId[b]];
			double h = 1.0 / (1 << bl->level);
			for (int ind = 0; ind < bl->nAll; ind++) {
				if (bl->boundary[ind]) {
					continue;
				}
				for (size_t q = bl->popIndex(ind, 0, 0); q < bl->popIndex(ind + 1, 0, 0); q++) {
					pop += bl->gc[q];
				}
				double c = bl->concentration[ind];
				int gi, gj, gk;
				bl->globalCoords(ind, gi, gj, gk);
				m[1] += c * (gi + 0.5) * h;
				m[2] += c * (gj + 0.5) * h;
				m[3] += c * (gk + 0.5) * h;
				m[0] += c;
			}
		}
		for (int d = 1; d < 4; d++) {
			m[d] /= m[0];
		}
		m[0] = pop;
		return m;
	}

	// smallest eigenvalue and |trace - 1| of A of the liquid cells, smallest N_k
	array<double, 3> fibreValidity(Mesh& mesh) {
		array<double, 3> r = { 1, 0, 0 };
		for (int b = 0; b < mesh.nBlock; b++) {
			ODF* bl = (ODF*)mesh.blocks[mesh.blockId[b]];
			for (int ind = 0; ind < bl->nAll; ind++) {
				if (!liquidCell(bl, ind)) {
					continue;
				}
				const double* A = &bl->orient[6 * ind];
				double val[3], vec[9];
				SpheroidOrientation::eigenSym(A, val, vec);
				r[0] = min(r[0], val[2]);
				r[1] = max(r[1], fabs(A[0] + A[1] + A[2] - 1));
				for (int k = 0; k < bl->M; k++) {
					r[2] = min(r[2], bl->Nk[(size_t)bl->M * ind + k]);
				}
			}
		}
		return r;
	}

	// Stokes settling velocity of a fibre of the orientation p (no inertia): M(p) (rhoP - 1) V g / nu
	array<double, 3> stokesVelocity(double d, double r, double rhoP, const double p[3], const double g[3], double nu) {
		double b = d / 2 / cbrt(r);
		double a[3] = { r * b, b, b }, KT[3], KR[3];
		LagrangeNoSphereParticles::resistance(a, KT, KR);
		double V = PI * d * d * d / 6;
		double F[3] = { (rhoP - 1) * V * g[0], (rhoP - 1) * V * g[1], (rhoP - 1) * V * g[2] };
		double pF = p[0] * F[0] + p[1] * F[1] + p[2] * F[2];
		array<double, 3> v;
		for (int i = 0; i < 3; i++) {
			v[i] = (F[i] / KT[1] + (1 / KT[0] - 1 / KT[1]) * p[i] * pF) / nu;
		}
		return v;
	}
}

// isotropic fibres (r = 3) settle with the mobility averaged over the orientations, the number is kept exactly
TEST(fiber_odf_isotropic_settling) {
	const double d = 1.0, rhoP = 20, g = 1e-4, nu = 0.02, r = 3;
	const int n = 1500;
	CaseSpec s = fibreBox("odf_iso", 1, 1, 6, nu);
	s.params["gz"] = num(-g);
	s.params["initializeWithHydroPress"] = "1";
	s.params["orientationLevel"] = "1";
	setFibres(s, d, rhoP, r, 0.005);
	s.concentration = [](int, int, int k) { return (k >= 28 && k < 40) ? 0.02 : 0.0; };
	auto mesh = buildMesh(s);
	array<double, 4> m0 = fibreMoments(*mesh);
	runSteps(*mesh, n);
	array<double, 4> m1 = fibreMoments(*mesh);
	// isotropic mean of M(p): (2 / KT_perp + 1 / KT_par) / 3
	double gv[3] = { 0, 0, -g }, vt = 0;
	const double axes[3][3] = { { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } };
	for (int a = 0; a < 3; a++) {
		vt -= stokesVelocity(d, r, rhoP, axes[a], gv, nu)[2] / 3;
	}
	array<double, 3> v = fibreValidity(*mesh);
	report("settling distance (Stokes, analytic)", vt * n);
	report("settling distance", m0[3] - m1[3]);
	report("relative change of the number of fibres", (m1[0] - m0[0]) / m0[0]);
	report("smallest N_k", v[2]);
	CHECK_NEAR(m1[0], m0[0], 1e-12 * m0[0]);
	CHECK_NEAR(m0[3] - m1[3], vt * n, 0.04 * vt * n);
	CHECK(v[0] > -1e-12 && v[1] < 1e-12);
}

// aligned fibres (r = 2) inclined by 45 degrees: every orientation has its own settling velocity, the cloud glides
TEST(fiber_odf_aligned_inclined_settling) {
	const double d = 0.75, rhoP = 20, g = 1e-4, nu = 0.02, r = 2;
	CaseSpec s = fibreBox("odf_inclined", 2, 2, 2, nu);
	s.params["gz"] = num(-g);
	s.params["initializeWithHydroPress"] = "1";
	setFibres(s, d, rhoP, r, 0.005);
	Sym A0 = alignedA(1, 0, 1);
	s.orientation = [A0](int, int, int) { return A0; };
	s.concentration = [](int i, int j, int k) { return (i >= 6 && i < 10 && j >= 6 && j < 10 && k >= 9 && k < 13) ? 0.02 : 0.0; };
	auto mesh = buildMesh(s);
	ODF* b0 = (ODF*)mesh->blocks[mesh->blockId[0]];
	int k0 = b0->grid->nearest(1, 0, 1);
	const double* p = &b0->grid->p[3 * k0];
	array<double, 4> m0 = fibreMoments(*mesh);
	runSteps(*mesh, 400);
	array<double, 4> m1 = fibreMoments(*mesh);
	double gv[3] = { 0, 0, -g };
	array<double, 3> w = stokesVelocity(d, r, rhoP, p, gv, nu);
	int ind;
	ODF* b = (ODF*)blockAtPoint(*mesh, 8.5, 8.5, 9.5, ind);
	double val[3], vec[9];
	SpheroidOrientation::eigenSym(&b->orient[6 * ind], val, vec);
	double drift = (m1[1] - m0[1]) / (m0[3] - m1[3]);
	report("p_x^2 of the grid orientation used", p[0] * p[0]);
	report("expected glide angle from the vertical [deg]", atan2(fabs(w[0]), fabs(w[2])) * 180 / PI);
	report("alignment (largest eigenvalue of A) in the cloud", val[0]);
	report("lateral drift / fall of the cloud / (w_x / -w_z)", drift / (w[0] / -w[2]));
	report("fall / (-w_z t)", (m0[3] - m1[3]) / (-w[2] * 400));
	report("relative change of the number of fibres", (m1[0] - m0[0]) / m0[0]);
	CHECK(val[0] > 0.99);
	CHECK(drift / (w[0] / -w[2]) > 0.95 && drift / (w[0] / -w[2]) < 1.02);
	CHECK_NEAR(m1[0], m0[0], 1e-11 * m0[0]); // round-off of the rotation in the 400 steps
}

// Couette flow: the orientation distribution of a cell follows the 0D operator with the same shear rate
TEST(fiber_odf_couette_follows_0d) {
	const double nu = 0.1, U = 0.05, r = 10, CI = 0.01;
	const int n = 1000;
	CaseSpec s = fibreCouette("odf_couette", nu, U);
	setFibres(s, 0.5, 1.0, r, 0.005);
	s.params["orientationDiffusion"] = num(CI);
	s.concentrationL = [](int, int, int, int) { return 0.01; };
	auto mesh = buildMesh(s);
	runSteps(*mesh, n);
	int ind;
	ODF* b = (ODF*)blockAtPoint(*mesh, 4.5, 4.5, 8.5, ind);
	const double* A = &b->orient[6 * ind];
	auto g = OrientationGrid::get(2, lambdaOf(r));
	vector<double> N(g->M);
	g->isotropic(1.0, N.data());
	double gam = U / 16;
	double L[9] = { 0, 0, gam, 0, 0, 0, 0, 0, 0 };
	for (int it = 0; it < n; it++) {
		g->rotate(N.data(), L, CI * gam, 1.0, 1, 0.5);
	}
	double A0[6];
	g->moments(N.data(), A0);
	report("A_xx (mesh)", A[0]);
	report("A_xx 0D", A0[0]);
	report("A_xz (mesh)", A[4]);
	report("A_xz 0D", A0[4]);
	array<double, 3> v = fibreValidity(*mesh);
	report("smallest N_k", v[2]);
	CHECK_NEAR(A[0], A0[0], 2e-3);
	CHECK_NEAR(A[4], A0[4], 2e-3);
	CHECK(A[0] > 0.45); // the fibres align with the flow
	CHECK(v[1] < 1e-12);
}

// dam break: the fibres of the cells that become gas go to the liquid with their orientations
TEST(fiber_odf_free_surface) {
	CaseSpec s = fibreBox("odf_dam", 2, 1, 2, 0.05);
	s.params["gz"] = "-2e-4";
	s.params["orientationLevel"] = "1";
	setFibres(s, 0.2, 2.0, 2.0, 0.01);
	s.flag = [](int i, int, int k) { return (i < 7 && k < 11) ? 1 : 2; };
	s.concentration = [](int i, int, int k) { return (i < 7 && k < 11) ? 5.0 : 0.0; };
	s.orientation = [](int, int, int) { return alignedA(0, 0, 1); };
	auto mesh = buildMesh(s);
	array<double, 4> q0 = fibreMoments(*mesh);
	runSteps(*mesh, 800);
	array<double, 4> q1 = fibreMoments(*mesh);
	array<double, 3> v = fibreValidity(*mesh);
	report("relative change of the number of fibres", (q1[0] - q0[0]) / q0[0]);
	report("smallest eigenvalue of A", v[0]);
	report("smallest N_k", v[2]);
	CHECK(mesh->getUmax() > 1e-3);
	CHECK_LT(fabs(q1[0] - q0[0]) / q0[0], 1e-12);
	CHECK(v[0] > -1e-12 && v[1] < 1e-12);
}

// refined box 16^3 (x < 8 refined): the fibres settle across the level interface, their number is kept
TEST(refinement_fiber_odf_settling) {
	CaseSpec s;
	s.name = "ref_odf";
	s.octree = octreeBlocks(2, 2, 2, 1, [](int l, int i, int, int) { return l == 0 && i == 0; });
	s.params = latticeParams(43, 8, 0.02);
	s.params["orientationLevel"] = "1";
	s.flagL = [](int, int, int, int) { return 1; };
	s.params["gx"] = "-1e-4";
	setFibres(s, 1.0, 20, 3.0, 0.005);
	s.concentrationL = [](int l, int i, int j, int k) {
		return (l == 0 && i >= 9 && i < 15 && j >= 4 && j < 12 && k >= 4 && k < 12) ? 0.05 : 0.0;
	};
	s.orientationL = [](int, int, int, int) { return alignedA(1, 1, 0); };
	auto mesh = buildMesh(s);
	double n0 = fibreMoments(*mesh)[0];
	double worst = 0;
	for (int k = 0; k < 5; k++) {
		runSteps(*mesh, 100, 100 * k);
		worst = max(worst, fabs(fibreMoments(*mesh)[0] - n0) / n0);
	}
	double fine = 0, total = 0;
	for (int b = 0; b < mesh->nBlock; b++) {
		ODF* bl = (ODF*)mesh->blocks[mesh->blockId[b]];
		for (int ind = 0; ind < bl->nAll; ind++) {
			if (bl->boundary[ind]) {
				continue;
			}
			total += bl->concentration[ind];
			if (bl->level > 0) {
				fine += bl->concentration[ind];
			}
		}
	}
	array<double, 3> v = fibreValidity(*mesh);
	report("relative change of the number of fibres", worst);
	report("part of the fibres in the finer half", fine / total);
	report("smallest N_k", v[2]);
	CHECK_LT(worst, 1e-10);
	CHECK(fine / total > 0.1);
	CHECK(v[0] > -1e-12 && v[1] < 1e-12);
}

// fibre stress: frozen aligned fibres in the lower half of a Couette flow raise the viscosity there,
// the stress balance gives du/dz (upper) / du/dz (lower) = 1 + 2 phi N_p p_x^2 p_z^2
TEST(fiber_odf_stress_viscosity) {
	const double nu = 0.1, U = 0.02, d = 0.5, Np = 10, phi = 0.05;
	const double V = PI * d * d * d / 6;
	double ratio[3] = { 0, 0, 0 }, expected = 0;
	for (int variant = 1; variant <= 2; variant++) {
		CaseSpec s = fibreCouette("odf_stress" + to_string(variant), nu, U);
		setFibres(s, d, 1.0, 10, 1e-4);
		s.params["fiberStress"] = to_string(variant);
		s.params["fiberParticleNumber"] = num(Np);
		s.params["fiberRotation"] = "0";
		s.params["orientationLevel"] = "1";
		s.concentrationL = [phi, V](int, int, int, int k) { return k < 8 ? phi / V : 0.0; };
		s.orientationL = [](int, int, int, int) { return alignedA(1, 0, 1); };
		auto mesh = buildMesh(s);
		ODF* b0 = (ODF*)mesh->blocks[mesh->blockId[0]];
		const double* p = &b0->grid->p[3 * b0->grid->nearest(1, 0, 1)];
		double expect = 1 + 2 * phi * Np * p[0] * p[0] * p[2] * p[2];
		runSteps(*mesh, 3000);
		auto ux = [&](int k) { return velocityAt(*mesh, 4, 4, k)[0]; };
		double lower = (ux(5) - ux(1)) / 4, upper = (ux(14) - ux(10)) / 4;
		ratio[variant] = upper / lower;
		expected = expect;
		report("variant " + to_string(variant) + ": du/dz upper / lower", upper / lower);
		report("variant " + to_string(variant) + ": expected", expect);
	}
	CHECK_NEAR(ratio[2], expected, 0.02 * expected);
	CHECK_NEAR(ratio[1], expected, 0.05 * expected);
}
