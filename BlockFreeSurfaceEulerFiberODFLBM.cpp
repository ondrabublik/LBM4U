/*
 * File:   BlockFreeSurfaceEulerFiberODFLBM.cpp
 *
 * Orientation resolved Eulerian fibres, problemID 43. See BlockFreeSurfaceEulerFiberODFLBM.h.
 */

#include "BlockFreeSurfaceEulerFiberODFLBM.h"
#include <cmath>
#include <stdexcept>
#include <algorithm>

using namespace std;

namespace {
	// Gaussian elimination with partial pivoting of the 6 x 6 system A x = b (b is replaced by x)
	void solve6(double A[36], double b[6]) {
		const int n = 6;
		for (int c = 0; c < n; c++) {
			int piv = c;
			for (int r = c + 1; r < n; r++) {
				if (fabs(A[n * r + c]) > fabs(A[n * piv + c])) {
					piv = r;
				}
			}
			if (piv != c) {
				for (int k = 0; k < n; k++) {
					swap(A[n * c + k], A[n * piv + k]);
				}
				swap(b[c], b[piv]);
			}
			for (int r = c + 1; r < n; r++) {
				double f = A[n * r + c] / A[n * c + c];
				for (int k = c; k < n; k++) {
					A[n * r + k] -= f * A[n * c + k];
				}
				b[r] -= f * b[c];
			}
		}
		for (int r = n - 1; r >= 0; r--) {
			double s = b[r];
			for (int k = r + 1; k < n; k++) {
				s -= A[n * r + k] * b[k];
			}
			b[r] = s / A[n * r + r];
		}
	}

	// fibre part of the stress per 2 mu phi N_p: A4 : D - (A : D) I / 3 (Voigt xx, yy, zz, xy, xz, yz)
	void fibreOperator(const double A4[15], const double A[6], const double D[6], double out[6]) {
		OrientationGrid::contract4(A4, D, out);
		double AD = A[0] * D[0] + A[1] * D[1] + A[2] * D[2] + 2 * (A[3] * D[3] + A[4] * D[4] + A[5] * D[5]);
		for (int m = 0; m < 3; m++) {
			out[m] -= AD / 3;
		}
	}
}

BlockFreeSurfaceEulerFiberODFLBM::BlockFreeSurfaceEulerFiberODFLBM(bool isFirst, Block** blocks, int nBlock, int nBlockMax, int* blockMap, int nBi, int nBj, int nBk, int indBlock, int level, int* indAll, int* indIn, int* indBound, int collisionModel, int viscosityModel, int nf, int* ex, int* ey, int* ez, double* w, int* opp, int ni, int nj, int nk, const ParamMap& par)
	: BlockFreeSurfaceEulerParticlesLBM(isFirst, blocks, nBlock, nBlockMax, blockMap, nBi, nBj, nBk, indBlock, level, indAll, indIn, indBound, collisionModel, viscosityModel, nf, ex, ey, ez, w, opp, ni, nj, nk, par) {
	if (nf != 15 && nf != 19) {
		throw invalid_argument("problemID 43 needs a 3D lattice (model 315 or 319)");
	}
	initOrientation(par, dParticle, ntot, "problemID 43");
	int s = getParInt("orientationLevel", par, false, 2);
	scheme = getParInt("orientationScheme", par, false, 1);
	cflMax = getParDouble("orientationCFL", par, false, 0.5);
	magic = getParDouble("adeMagic", par, false, 0.25);
	fiberStress = getParInt("fiberStress", par, false, 0);
	rotation = getParInt("fiberRotation", par, false, 1);
	double npDefault = aspectRatio > 1 ? aspectRatio * aspectRatio / (3 * log(2 * aspectRatio)) : 0.0;
	fiberNp = getParDouble("fiberParticleNumber", par, false, npDefault);
	if (scheme < 0 || scheme > 1 || !(cflMax > 0) || !(magic > 0) || fiberStress < 0 || fiberStress > 2 || fiberNp < 0) {
		throw invalid_argument("problemID 43: orientationScheme 0 or 1, orientationCFL > 0, adeMagic > 0, fiberStress 0..2, fiberParticleNumber >= 0 required");
	}
	grid = OrientationGrid::get(s, lambdaJ);
	M = grid->M;

	// populations: M orientations x 7 directions per cell
	delete[] gc;
	delete[] g;
	delete[] released;
	delete[] exchangeCorr;
	nComp = M;
	nDir = NQ;
	gc = new double[(size_t)ntot * M * NQ]();
	g = new double[(size_t)ntot * M * NQ]();
	released = new double[(size_t)ntot * M]();
	exchangeCorr = new double[(size_t)ntot * M]();
	Nk = new double[(size_t)ntot * M]();
	tauM = new double[ntot];
	tauP = new double[ntot];
	A4 = fiberStress > 0 ? new double[(size_t)15 * ntot]() : nullptr;
	w7[0] = 0.25;
	for (int i = 1; i < NQ; i++) {
		w7[i] = 0.125;
	}
	tauM0 = 0.5 + diffusLB / CS2;
	overpackLB = tauOverPack / 3; // overpackDiffusivity (lattice units)
	tauFront7 = tauFront / (3 * theta) / CS2; // frontDiffusivity (lattice units) / cs2 of D3Q7
	for (int i = 0; i < ntot; i++) {
		tauM[i] = tauM0;
		tauP[i] = 0.5 + magic / (tauM0 - 0.5);
	}
	vs.assign(3 * M, 0.0);
	extraStressHook = fiberStress > 0;
	if (fiberStress > 0 && fiberNp == 0 && isFirst) {
		cout << "warning: problemID 43: fiberParticleNumber is 0 (default only for r > 1), the fibre stress is zero" << endl;
	}

	if (isFirst) {
		cout << "fibres (problemID 43): " << M << " orientations (orientationLevel " << s << "), "
			<< (scheme ? "MUSCL" : "upwind") << ", tau- = " << tauM0 << ", tau+ = " << tauP[0]
			<< ", fibre stress " << fiberStress << " (N_p = " << fiberNp << "), " << (size_t)M * (2 * NQ + 3) * 8 / 1024.0
			<< " kB per cell" << endl;
		if (tauM0 < 0.505) {
			cout << "warning: tau- is close to 0.5, the transport of the fibres may oscillate (increase particleDiffusivity)" << endl;
		}
	}
}

BlockFreeSurfaceEulerFiberODFLBM::~BlockFreeSurfaceEulerFiberODFLBM() {
	delete[] Nk;
	delete[] tauM;
	delete[] tauP;
	delete[] A4;
}

void BlockFreeSurfaceEulerFiberODFLBM::readInitConcentration(int id, string simulPath) {
	BlockFreeSurfaceEulerParticlesLBM::readInitConcentration(id, simulPath);
	readOrientation(simulPath + "init/orientation" + fileTag + ".txt", nAll, indAll);
	// optional orientation distribution: M values N_k / c per cell
	string fileName = simulPath + "init/odf" + fileTag + ".txt";
	ifstream f(fileName);
	if (!f.is_open()) {
		return;
	}
	odfFile = true;
	string line;
	for (int i = 0; i < nAll; i++) {
		int ind = indAll[i];
		if (!getline(f, line)) {
			throw runtime_error("Error in " + fileName + ": expected " + to_string(nAll) + " lines");
		}
		istringstream is(line);
		for (int k = 0; k < M; k++) {
			double v;
			if (!(is >> v) || v < 0) {
				throw runtime_error("Error in " + fileName + ": expected " + to_string(M) + " non-negative values on line " + to_string(i + 1));
			}
			Nk[(size_t)M * ind + k] = v;
		}
	}
}

void BlockFreeSurfaceEulerFiberODFLBM::updateSettling() {
	double F[3];
	for (int a = 0; a < 3; a++) {
		F[a] = (massParticle - volumeParticle) * G[a];
	}
	double dm = 1 / KTpar - 1 / KTperp;
	for (int k = 0; k < M; k++) {
		const double* p = &grid->p[3 * k];
		double pF = p[0] * F[0] + p[1] * F[1] + p[2] * F[2];
		for (int a = 0; a < 3; a++) {
			vs[3 * k + a] = (F[a] / KTperp + dm * p[a] * pF) / vLB;
		}
	}
}

void BlockFreeSurfaceEulerFiberODFLBM::fibreVelocity(int ind, int k, double v[3]) const {
	const double* s = &vs[3 * k];
	double sv[3] = { s[0], s[1], s[2] };
	if (wallDistance && wallDistance[ind] < 1) {
		const double* n = &wallDistanceGradient[3 * ind];
		double nn = n[0] * n[0] + n[1] * n[1] + n[2] * n[2];
		double sl = sv[0] * n[0] + sv[1] * n[1] + sv[2] * n[2];
		if (nn > 0 && sl < 0) {
			for (int a = 0; a < 3; a++) {
				sv[a] -= sl * n[a] / nn;
			}
		}
	}
	v[0] = UF[ind] + sv[0];
	v[1] = VF[ind] + sv[1];
	v[2] = WF[ind] + sv[2];
}

void BlockFreeSurfaceEulerFiberODFLBM::computeInitDistributionScalar() {
	updateSettling();
	double lastA[6] = { -1, 0, 0, 0, 0, 0 };
	vector<double> unitN(M);
	for (int i = 0; i < nAll; i++) {
		int ind = indAll[i];
		UF[ind] = U[ind];
		VF[ind] = V[ind];
		WF[ind] = W[ind];
		double* N = &Nk[(size_t)M * ind];
		if (!liquid(ind)) {
			for (int k = 0; k < M; k++) {
				N[k] = 0;
			}
			continue;
		}
		double c = max(concentration[ind], 0.0);
		if (odfFile) {
			double sum = 0;
			for (int k = 0; k < M; k++) {
				sum += N[k];
			}
			for (int k = 0; k < M; k++) {
				N[k] = sum > 0 ? c * N[k] / sum : 0;
			}
			if (sum == 0) {
				grid->isotropic(c, N);
			}
		}
		else {
			const double* A = &orient[6 * ind];
			bool same = true;
			for (int m = 0; m < 6; m++) {
				same = same && A[m] == lastA[m];
			}
			if (!same) {
				grid->bingham(A, 1.0, unitN.data());
				for (int m = 0; m < 6; m++) {
					lastA[m] = A[m];
				}
			}
			for (int k = 0; k < M; k++) {
				N[k] = c * unitN[k];
			}
		}
		grid->moments(N, &orient[6 * ind]);
		for (int k = 0; k < M; k++) {
			double v[3];
			fibreVelocity(ind, k, v);
			for (int q = 0; q < NQ; q++) {
				double ev = q == 0 ? 0 : (ex[q] * v[0] + ey[q] * v[1] + ez[q] * v[2]) / CS2;
				double geq = w7[q] * N[k] * (1 + ev);
				gc[popIndex(ind, k, q)] = geq;
				g[popIndex(ind, k, q)] = geq;
			}
		}
	}
}

void BlockFreeSurfaceEulerFiberODFLBM::prepareParticleStep() {
	velocityGradient(gradU);
	interpolateFluidVelocity();
}

// inertialess fibres: the force on the liquid is the weight with buoyancy, UP is the mean fibre velocity (output)
void BlockFreeSurfaceEulerFiberODFLBM::computeNewParticleVelocityField(double*, double*) {
	updateSettling();
	for (int i = 0; i < nAll; i++) {
		int ind = indAll[i];
		if (!liquid(ind)) {
			UP[ind] = VP[ind] = WP[ind] = 0;
			Gx[ind] = Gy[ind] = Gz[ind] = 0;
			continue;
		}
		double c = max(concentration[ind], 0.0);
		double v[3] = { 0, 0, 0 }, vk[3];
		const double* N = &Nk[(size_t)M * ind];
		for (int k = 0; k < M; k++) {
			if (N[k] == 0) {
				continue;
			}
			fibreVelocity(ind, k, vk);
			for (int a = 0; a < 3; a++) {
				v[a] += N[k] * vk[a];
			}
		}
		UP[ind] = c > 0 ? v[0] / c : UF[ind];
		VP[ind] = c > 0 ? v[1] / c : VF[ind];
		WP[ind] = c > 0 ? v[2] / c : WF[ind];
		double fw = c * (massParticle - volumeParticle);
		Gx[ind] = fw * G[0];
		Gy[ind] = fw * G[1];
		Gz[ind] = fw * G[2];
	}
}

// streaming of the D3Q7 populations of all orientations, walls and gas reflect them
void BlockFreeSurfaceEulerFiberODFLBM::propagateScalarCell(int ind) {
	if (!liquid(ind)) {
		return;
	}
	for (int k = 0; k < M; k++) {
		g[popIndex(ind, k, 0)] = gc[popIndex(ind, k, 0)];
	}
	for (int p = 1; p < NQ; p++) {
		int bl = nbBlock(ind, p);
		int loc = nbLocal(ind, p);
		bool open = bl > -1 && bl < nBlockMax && blocks[bl] && !blocks[bl]->boundary[loc];
		if (open) {
			int fm = ((BlockFreeSurface*)blocks[bl])->flagMap[loc];
			open = fm == 1 || fm == 3;
		}
		int o = opp[p];
		if (open) {
			const BlockFreeSurfaceEulerFiberODFLBM* nb = (const BlockFreeSurfaceEulerFiberODFLBM*)blocks[bl];
			for (int k = 0; k < M; k++) {
				g[popIndex(ind, k, o)] = nb->gc[nb->popIndex(loc, k, o)];
			}
		}
		else {
			for (int k = 0; k < M; k++) {
				g[popIndex(ind, k, o)] = gc[popIndex(ind, k, p)];
			}
		}
	}
}

// exchange with the other level (refined mesh) and the rotation: the change of N_k goes to the populations with w_i
void BlockFreeSurfaceEulerFiberODFLBM::applyExchangeCorr() {
	vector<double> N(M);
	for (int i = 0; i < nAll; i++) {
		int ind = indAll[i];
		double* corr = &exchangeCorr[(size_t)M * ind];
		bool use = !boundary[ind] && liquid(ind);
		if (!use) {
			for (int k = 0; k < M; k++) {
				corr[k] = 0;
			}
			continue;
		}
		double c = 0;
		for (int k = 0; k < M; k++) {
			double s = corr[k];
			corr[k] = 0;
			const double* gp = &g[popIndex(ind, k, 0)];
			double sum = 0;
			for (int q = 0; q < NQ; q++) {
				sum += gp[q];
			}
			N[k] = sum + s;
			c += N[k];
			// populations: + w_i (N_new - sum) below; the exchange alone first
			if (s != 0) {
				double* gw = &g[popIndex(ind, k, 0)];
				for (int q = 0; q < NQ; q++) {
					gw[q] += w7[q] * s;
				}
			}
		}
		if (!rotation || c <= 0) {
			continue;
		}
		const double* L = &gradU[9 * ind];
		double DD = 0, LL = 0;
		for (int a = 0; a < 3; a++) {
			for (int b = 0; b < 3; b++) {
				double d = (L[3 * a + b] + L[3 * b + a]) / 2;
				DD += d * d;
				LL += L[3 * a + b] * L[3 * a + b];
			}
		}
		if (LL == 0) {
			continue;
		}
		double Dr = rotaryDiffusion * sqrt(2 * DD);
		vector<double> N0(N);
		grid->rotate(N.data(), L, Dr, 1.0, scheme, cflMax);
		for (int k = 0; k < M; k++) {
			double d = N[k] - N0[k];
			if (d == 0) {
				continue;
			}
			double* gw = &g[popIndex(ind, k, 0)];
			for (int q = 0; q < NQ; q++) {
				gw[q] += w7[q] * d;
			}
		}
	}
}

// tau- of the cell: diffusivity, artificial diffusion at steep fronts and above the packing limit (as problemID 4)
void BlockFreeSurfaceEulerFiberODFLBM::setTau() {
	for (int i = 0; i < nAll; i++) {
		int ind = indAll[i];
		if (!liquid(ind)) {
			continue;
		}
		double cm = concentration[ind];
		double d2 = 0;
		for (int p = 1; p < NQ; p += 2) {
			double cf = cm, cb = cm;
			int bl = nbBlock(ind, p), loc = nbLocal(ind, p);
			if (bl > -1 && bl < nBlockMax && blocks[bl] && !blocks[bl]->boundary[loc]) {
				cf = ((BlockFreeSurfaceEulerParticlesLBM*)blocks[bl])->concentration[loc];
			}
			bl = nbBlock(ind, opp[p]);
			loc = nbLocal(ind, opp[p]);
			if (bl > -1 && bl < nBlockMax && blocks[bl] && !blocks[bl]->boundary[loc]) {
				cb = ((BlockFreeSurfaceEulerParticlesLBM*)blocks[bl])->concentration[loc];
			}
			// dimensionless front indicator of problemID 4 (0 in linear profiles, 1 at an isolated peak)
			double scale = fabs(cf) + 2 * fabs(cm) + fabs(cb);
			if (scale > 0) {
				d2 = max(d2, fabs(cf - 2 * cm + cb) / scale);
			}
		}
		double overpack = max((cm - concentrationLimit) / concentrationLimit, 0.0);
		double tm = tauM0 + tauFront7 * d2 + overpack * overpackLB / CS2;
		tauM[ind] = tm;
		tauP[ind] = 0.5 + magic / (tm - 0.5);
	}
}

void BlockFreeSurfaceEulerFiberODFLBM::calculConcentration() {
	concentrationSum = 0.0;
	concentrationMax = 0.0;
	for (int i = 0; i < nAll; i++) {
		int ind = indAll[i];
		double* N = &Nk[(size_t)M * ind];
		concentration[ind] = 0;
		user_def[ind] = 0;
		if (!liquid(ind)) {
			for (int k = 0; k < M; k++) {
				N[k] = 0;
			}
			continue;
		}
		double c = 0;
		for (int k = 0; k < M; k++) {
			const double* gp = &g[popIndex(ind, k, 0)];
			double s = 0;
			for (int q = 0; q < NQ; q++) {
				s += gp[q];
			}
			N[k] = s;
			c += s;
		}
		concentration[ind] = c;
		user_def[ind] = tauM[ind];
		concentrationSum += c;
		concentrationMax = max(concentrationMax, c);
		if (c > 0) {
			grid->moments(N, &orient[6 * ind]);
			if (A4) {
				grid->moments4(N, &A4[15 * ind]);
			}
		}
	}
}

// TRT of the D3Q7 populations, the pairs (1, 2), (3, 4), (5, 6) of the fluid lattice are opposite directions
void BlockFreeSurfaceEulerFiberODFLBM::collisionScalar() {
	for (int i = 0; i < nAll; i++) {
		int ind = indAll[i];
		if (!liquid(ind)) {
			continue;
		}
		double om = 1 / tauM[ind], op = 1 / tauP[ind];
		for (int k = 0; k < M; k++) {
			size_t b0 = popIndex(ind, k, 0);
			const double* gp = &g[b0];
			double* gq = &gc[b0];
			double n = 0;
			for (int q = 0; q < NQ; q++) {
				n += gp[q];
			}
			double v[3];
			fibreVelocity(ind, k, v);
			gq[0] = gp[0] - op * (gp[0] - w7[0] * n);
			for (int q = 1; q < NQ; q += 2) {
				int o = opp[q];
				double ev = (ex[q] * v[0] + ey[q] * v[1] + ez[q] * v[2]) / CS2;
				double ep = w7[q] * n, em = w7[q] * n * ev;
				double gplus = 0.5 * (gp[q] + gp[o]), gminus = 0.5 * (gp[q] - gp[o]);
				double dp = op * (gplus - ep), dm = om * (gminus - em);
				gq[q] = gp[q] - dp - dm;
				gq[o] = gp[o] - dp + dm;
			}
		}
	}
}

bool BlockFreeSurfaceEulerFiberODFLBM::releaseDryCells() {
	anyReleased = false;
	for (int i = 0; i < nAll; i++) {
		int ind = indAll[i];
		double* rel = &released[(size_t)M * ind];
		for (int k = 0; k < M; k++) {
			rel[k] = 0;
		}
		if (boundary[ind] || liquid(ind)) {
			continue;
		}
		double tot = 0;
		for (size_t q = popIndex(ind, 0, 0); q < popIndex(ind + 1, 0, 0); q++) {
			tot += gc[q];
		}
		if (tot == 0) {
			continue;
		}
		double s = 0;
		liquidStencil(ind, [&s](BlockFreeSurface*, int, double wgt) { s += wgt; });
		if (s > 0) { // otherwise the fibres wait until the liquid returns
			for (int k = 0; k < M; k++) {
				double sum = 0;
				for (int q = 0; q < NQ; q++) {
					sum += gc[popIndex(ind, k, q)];
					gc[popIndex(ind, k, q)] = 0;
					g[popIndex(ind, k, q)] = 0;
				}
				rel[k] = sum / s;
			}
			anyReleased = true;
		}
	}
	return anyReleased;
}

// the collected fibres keep their orientation and are added at rest
void BlockFreeSurfaceEulerFiberODFLBM::collectReleased() {
	vector<double> add(M);
	for (int i = 0; i < nAll; i++) {
		int ind = indAll[i];
		if (boundary[ind] || !liquid(ind)) {
			continue;
		}
		fill(add.begin(), add.end(), 0.0);
		bool any = false;
		int Mloc = M;
		stencil27(ind, [&](BlockFreeSurface* b, int loc, double wgt) {
			const double* rel = &((BlockFreeSurfaceEulerFiberODFLBM*)b)->released[(size_t)Mloc * loc];
			for (int k = 0; k < Mloc; k++) {
				if (rel[k] != 0) {
					add[k] += wgt * rel[k];
					any = true;
				}
			}
		});
		if (!any) {
			continue;
		}
		for (int k = 0; k < M; k++) {
			if (add[k] == 0) {
				continue;
			}
			concentration[ind] += add[k];
			for (int q = 0; q < NQ; q++) {
				gc[popIndex(ind, k, q)] += w7[q] * add[k];
			}
		}
	}
}

void BlockFreeSurfaceEulerFiberODFLBM::prolongCell(int ind, const Block* src, int sInd) {
	BlockFreeSurface::prolongCell(ind, src, sInd);
	const BlockFreeSurfaceEulerFiberODFLBM* s = (const BlockFreeSurfaceEulerFiberODFLBM*)src;
	concentration[ind] = s->concentration[sInd] / 8;
	for (size_t q = 0; q < (size_t)M * NQ; q++) {
		gc[popIndex(ind, 0, 0) + q] = s->gc[s->popIndex(sInd, 0, 0) + q] / 8;
		g[popIndex(ind, 0, 0) + q] = s->g[s->popIndex(sInd, 0, 0) + q] / 8;
	}
	for (int k = 0; k < M; k++) {
		Nk[(size_t)M * ind + k] = s->Nk[(size_t)M * sInd + k] / 8;
	}
	for (int m = 0; m < 6; m++) {
		orient[6 * ind + m] = s->orient[6 * sInd + m];
	}
	tauM[ind] = s->tauM[sInd];
	tauP[ind] = s->tauP[sInd];
	UP[ind] = s->UP[sInd];
	VP[ind] = s->VP[sInd];
	WP[ind] = s->WP[sInd];
	UF[ind] = s->UF[sInd];
	VF[ind] = s->VF[sInd];
	WF[ind] = s->WF[sInd];
}

void BlockFreeSurfaceEulerFiberODFLBM::restrictCell(int ind, Block* const* src, const int* sInd) {
	BlockFreeSurface::restrictCell(ind, src, sInd);
	double c = 0, u[3] = { 0, 0, 0 }, uf[3] = { 0, 0, 0 };
	int n = 0;
	size_t base = popIndex(ind, 0, 0);
	for (size_t q = 0; q < (size_t)M * NQ; q++) {
		gc[base + q] = 0;
	}
	double* N = &Nk[(size_t)M * ind];
	for (int k = 0; k < M; k++) {
		N[k] = 0;
	}
	for (int o = 0; o < 8; o++) {
		const BlockFreeSurfaceEulerFiberODFLBM* s = (const BlockFreeSurfaceEulerFiberODFLBM*)src[o];
		if (!s || s->boundary[sInd[o]]) {
			continue;
		}
		int si = sInd[o];
		c += s->concentration[si];
		u[0] += s->UP[si];
		u[1] += s->VP[si];
		u[2] += s->WP[si];
		uf[0] += s->UF[si];
		uf[1] += s->VF[si];
		uf[2] += s->WF[si];
		size_t sb = s->popIndex(si, 0, 0);
		for (size_t q = 0; q < (size_t)M * NQ; q++) {
			gc[base + q] += s->gc[sb + q];
		}
		for (int k = 0; k < M; k++) {
			N[k] += s->Nk[(size_t)M * si + k];
		}
		n++;
	}
	concentration[ind] = c;
	UP[ind] = n ? u[0] / n : 0;
	VP[ind] = n ? u[1] / n : 0;
	WP[ind] = n ? u[2] / n : 0;
	UF[ind] = n ? uf[0] / n : 0;
	VF[ind] = n ? uf[1] / n : 0;
	WF[ind] = n ? uf[2] / n : 0;
	grid->moments(N, &orient[6 * ind]);
	tauM[ind] = tauM0;
	tauP[ind] = 0.5 + magic / (tauM0 - 0.5);
}

// fibre stress of the cell from the strain rate of the liquid: explicit (D from fneq) or implicit
// ((I + alpha A) D = D0, alpha = phi N_p (tau - 1/2) / tau, the stress is part of the non-equilibrium moment)
bool BlockFreeSurfaceEulerFiberODFLBM::extraStress(int ind, const double* fneq, double tau, double sigma[6]) {
	double c = concentration[ind];
	if (c <= 0 || fiberNp == 0) {
		return false;
	}
	double rho = Rho[ind] > 0 ? Rho[ind] : 1.0;
	double Pi[6] = { 0, 0, 0, 0, 0, 0 };
	for (int p = 0; p < nf; p++) {
		double x = ex[p], y = ey[p], z = ez[p];
		Pi[0] += x * x * fneq[p];
		Pi[1] += y * y * fneq[p];
		Pi[2] += z * z * fneq[p];
		Pi[3] += x * y * fneq[p];
		Pi[4] += x * z * fneq[p];
		Pi[5] += y * z * fneq[p];
	}
	// D = -Pi_neq / (2 rho cs^2 tau), cs^2 = 1/3
	double D[6];
	for (int m = 0; m < 6; m++) {
		D[m] = -1.5 * Pi[m] / (rho * tau);
	}
	double phiNp = c * volumeParticle * fiberNp;
	const double* A = &orient[6 * ind];
	const double* a4 = &A4[15 * ind];
	if (fiberStress == 2) {
		double alpha = phiNp * (tau - 0.5) / tau;
		double Mx[36];
		for (int n = 0; n < 6; n++) {
			double e[6] = { 0, 0, 0, 0, 0, 0 }, col[6];
			e[n] = 1;
			fibreOperator(a4, A, e, col);
			for (int m = 0; m < 6; m++) {
				Mx[6 * m + n] = (m == n ? 1.0 : 0.0) + alpha * col[m];
			}
		}
		solve6(Mx, D);
	}
	double op[6];
	fibreOperator(a4, A, D, op);
	double mu = rho * (tau - 0.5) / 3;
	double f = 2 * mu * phiNp * (flagMap[ind] == 3 ? min(max(vof[ind], 0.0), 1.0) : 1.0);
	for (int m = 0; m < 6; m++) {
		sigma[m] = f * op[m];
	}
	return true;
}
