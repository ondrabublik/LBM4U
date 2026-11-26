/*
 * File:   OrientationGrid.cpp
 *
 * Geodesic grid of the orientations and the finite volume rotation operator of problemID 43.
 * See OrientationGrid.h.
 */

#include "OrientationGrid.h"
#include <cmath>
#include <map>
#include <array>
#include <mutex>
#include <stdexcept>
#include <algorithm>
#include <string>

using namespace std;

namespace {
	typedef array<double, 3> V3;

	V3 sub(const V3& a, const V3& b) { return { a[0] - b[0], a[1] - b[1], a[2] - b[2] }; }
	V3 add(const V3& a, const V3& b) { return { a[0] + b[0], a[1] + b[1], a[2] + b[2] }; }
	V3 scale(const V3& a, double s) { return { a[0] * s, a[1] * s, a[2] * s }; }
	double dot(const V3& a, const V3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
	V3 cross(const V3& a, const V3& b) { return { a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0] }; }
	double norm(const V3& a) { return sqrt(dot(a, a)); }
	V3 unit(const V3& a) { return scale(a, 1 / norm(a)); }
	double angle(const V3& a, const V3& b) { return atan2(norm(cross(a, b)), dot(a, b)); }

	// area of the spherical triangle of the unit vectors a, b, c (van Oosterom & Strackee)
	double triangleArea(const V3& a, const V3& b, const V3& c) {
		double num = fabs(dot(a, cross(b, c)));
		double den = 1 + dot(a, b) + dot(b, c) + dot(c, a);
		return 2 * atan2(num, den);
	}

	// Gaussian elimination with partial pivoting, n x n, A[n * row + col]; false if singular
	bool solve(int n, double* A, double* b) {
		for (int c = 0; c < n; c++) {
			int piv = c;
			for (int r = c + 1; r < n; r++) {
				if (fabs(A[n * r + c]) > fabs(A[n * piv + c])) {
					piv = r;
				}
			}
			if (fabs(A[n * piv + c]) < 1e-300) {
				return false;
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
		return true;
	}

	// exponents (nx, ny, nz) of the 15 components of a symmetric fourth order tensor
	struct Idx4 {
		int table[81];
		Idx4() {
			int index[5][5];
			int n = 0;
			for (int nx = 4; nx >= 0; nx--) {
				for (int ny = 4 - nx; ny >= 0; ny--) {
					index[nx][ny] = n++;
				}
			}
			for (int t = 0; t < 81; t++) {
				int c[3] = { 0, 0, 0 };
				int r = t;
				for (int d = 0; d < 4; d++) {
					c[r % 3]++;
					r /= 3;
				}
				table[t] = index[c[0]][c[1]];
			}
		}
	};
	const Idx4 IDX4;

	const int VI[6] = { 0, 1, 2, 0, 0, 1 }; // Voigt order xx, yy, zz, xy, xz, yz
	const int VJ[6] = { 0, 1, 2, 1, 2, 2 };
}

int OrientationGrid::idx4(int i, int j, int k, int l) {
	return IDX4.table[i + 3 * (j + 3 * (k + 3 * l))];
}

shared_ptr<const OrientationGrid> OrientationGrid::get(int s, double lambda) {
	static mutex m;
	static map<pair<int, double>, shared_ptr<const OrientationGrid> > cache;
	lock_guard<mutex> lock(m);
	auto key = make_pair(s, lambda);
	auto it = cache.find(key);
	if (it != cache.end()) {
		return it->second;
	}
	auto g = make_shared<const OrientationGrid>(s, lambda);
	cache[key] = g;
	return g;
}

OrientationGrid::OrientationGrid(int s, double lam) : level(s), lambda(lam) {
	if (s < 0 || s > 5) {
		throw invalid_argument("orientationLevel must be 0..5 (M = 5 4^s + 1 orientations)");
	}
	// icosahedron
	const double phi = (1 + sqrt(5.0)) / 2;
	vector<V3> v;
	for (int a = -1; a <= 1; a += 2) {
		for (int b = -1; b <= 1; b += 2) {
			v.push_back(unit({ 0, (double)a, b * phi }));
			v.push_back(unit({ (double)a, b * phi, 0 }));
			v.push_back(unit({ b * phi, 0, (double)a }));
		}
	}
	vector<array<int, 3> > faces;
	double edge0 = 1e9;
	for (size_t i = 1; i < v.size(); i++) {
		edge0 = min(edge0, norm(sub(v[0], v[i])));
	}
	auto adjacent = [&](int i, int j) { return fabs(norm(sub(v[i], v[j])) - edge0) < 1e-9; };
	for (int i = 0; i < 12; i++) {
		for (int j = i + 1; j < 12; j++) {
			for (int k = j + 1; k < 12; k++) {
				if (adjacent(i, j) && adjacent(j, k) && adjacent(i, k)) {
					array<int, 3> f = { i, j, k };
					if (dot(cross(sub(v[j], v[i]), sub(v[k], v[i])), add(add(v[i], v[j]), v[k])) < 0) {
						swap(f[1], f[2]);
					}
					faces.push_back(f);
				}
			}
		}
	}
	// subdivision
	for (int r = 0; r < s; r++) {
		map<pair<int, int>, int> mid;
		auto midpoint = [&](int a, int b) {
			auto key = make_pair(min(a, b), max(a, b));
			auto it = mid.find(key);
			if (it != mid.end()) {
				return it->second;
			}
			v.push_back(unit(add(v[a], v[b])));
			int id = (int)v.size() - 1;
			mid[key] = id;
			return id;
		};
		vector<array<int, 3> > nf;
		for (auto& f : faces) {
			int ab = midpoint(f[0], f[1]), bc = midpoint(f[1], f[2]), ca = midpoint(f[2], f[0]);
			nf.push_back({ f[0], ab, ca });
			nf.push_back({ f[1], bc, ab });
			nf.push_back({ f[2], ca, bc });
			nf.push_back({ ab, bc, ca });
		}
		faces.swap(nf);
	}
	int V = (int)v.size();

	// antipodal pairs and representatives (the vertex with the larger (z, y, x))
	map<array<long long, 3>, int> where;
	auto key = [](const V3& a) {
		return array<long long, 3>{ llround(a[0] * 1e9), llround(a[1] * 1e9), llround(a[2] * 1e9) };
	};
	for (int i = 0; i < V; i++) {
		where[key(v[i])] = i;
	}
	vector<int> rep(V, -1), sgn(V, 0);
	M = 0;
	for (int i = 0; i < V; i++) {
		if (rep[i] >= 0) {
			continue;
		}
		auto it = where.find(key(scale(v[i], -1)));
		if (it == where.end()) {
			throw logic_error("OrientationGrid: vertex without antipode");
		}
		int j = it->second;
		const V3& a = v[i];
		bool iFirst = a[2] > 1e-12 || (fabs(a[2]) <= 1e-12 && (a[1] > 1e-12 || (fabs(a[1]) <= 1e-12 && a[0] > 0)));
		int r0 = iFirst ? i : j, r1 = iFirst ? j : i;
		rep[r0] = M;
		sgn[r0] = 1;
		rep[r1] = M;
		sgn[r1] = -1;
		p.push_back(v[r0][0]);
		p.push_back(v[r0][1]);
		p.push_back(v[r0][2]);
		M++;
	}

	// circumcentres of the triangles (vertices of the Voronoi cells)
	vector<V3> cc(faces.size());
	map<pair<int, int>, vector<int> > edgeFaces;
	for (size_t f = 0; f < faces.size(); f++) {
		const auto& t = faces[f];
		cc[f] = unit(cross(sub(v[t[1]], v[t[0]]), sub(v[t[2]], v[t[0]])));
		for (int e = 0; e < 3; e++) {
			int a = t[e], b = t[(e + 1) % 3];
			edgeFaces[make_pair(min(a, b), max(a, b))].push_back((int)f);
		}
	}

	area.assign(M, 0.0);
	cellEdges.assign(M, vector<int>());
	nb.assign(M, vector<int>());
	vector<vector<V3> > nbPos(M);
	map<pair<int, int>, int> folded;
	for (auto& ef : edgeFaces) {
		int i = ef.first.first, j = ef.first.second;
		if (ef.second.size() != 2) {
			throw logic_error("OrientationGrid: open triangulation");
		}
		const V3& c1 = cc[ef.second[0]];
		const V3& c2 = cc[ef.second[1]];
		if (sgn[i] > 0) {
			area[rep[i]] += triangleArea(v[i], c1, c2);
			nb[rep[i]].push_back(rep[j]);
			nbPos[rep[i]].push_back(v[j]);
		}
		if (sgn[j] > 0) {
			area[rep[j]] += triangleArea(v[j], c1, c2);
			nb[rep[j]].push_back(rep[i]);
			nbPos[rep[j]].push_back(v[i]);
		}
		int ki = rep[i], kj = rep[j];
		auto fk = make_pair(min(ki, kj), max(ki, kj));
		if (folded.count(fk)) {
			continue; // the antipodal image of an edge already stored
		}
		folded[fk] = (int)edges.size();
		Edge e;
		e.k = ki;
		e.l = kj;
		V3 q = unit(add(c1, c2));
		V3 nu = unit(sub(v[j], v[i]));
		e.ell = angle(c1, c2);
		e.ellTilde = 2 * sin(e.ell / 2);
		e.dist = angle(v[i], v[j]);
		for (int a = 0; a < 3; a++) {
			for (int b = 0; b < 3; b++) {
				e.beta[3 * a + b] = 0.5 * ((nu[a] * q[b] - q[a] * nu[b]) + lambda * (nu[a] * q[b] + q[a] * nu[b]));
			}
			e.rk[a] = sgn[i] * (q[a] - v[i][a]);
			e.rl[a] = sgn[j] * (q[a] - v[j][a]);
		}
		cellEdges[ki].push_back((int)edges.size());
		cellEdges[kj].push_back((int)edges.size());
		edges.push_back(e);
	}

	// least squares gradient in the tangent plane of every representative
	G.assign(M, vector<double>());
	for (int k = 0; k < M; k++) {
		V3 pk = { p[3 * k], p[3 * k + 1], p[3 * k + 2] };
		V3 helper = fabs(pk[0]) < 0.9 ? V3{ 1, 0, 0 } : V3{ 0, 1, 0 };
		V3 t1 = unit(cross(pk, helper));
		V3 t2 = cross(pk, t1);
		size_t n = nb[k].size();
		vector<double> x(n), y(n);
		double m11 = 0, m12 = 0, m22 = 0;
		for (size_t j = 0; j < n; j++) {
			V3 d = sub(nbPos[k][j], pk);
			x[j] = dot(d, t1);
			y[j] = dot(d, t2);
			m11 += x[j] * x[j];
			m12 += x[j] * y[j];
			m22 += y[j] * y[j];
		}
		double det = m11 * m22 - m12 * m12;
		G[k].assign(3 * n, 0.0);
		for (size_t j = 0; j < n; j++) {
			double gx = (m22 * x[j] - m12 * y[j]) / det;
			double gy = (-m12 * x[j] + m11 * y[j]) / det;
			for (int a = 0; a < 3; a++) {
				G[k][3 * j + a] = gx * t1[a] + gy * t2[a];
			}
		}
	}
}

void OrientationGrid::edgeVelocities(const double L[9], double* a) const {
	for (size_t e = 0; e < edges.size(); e++) {
		const double* b = edges[e].beta;
		double s = 0;
		for (int k = 0; k < 9; k++) {
			s += L[k] * b[k];
		}
		a[e] = s;
	}
}

void OrientationGrid::rate(const double* N, const double* a, double Dr, int scheme, double* dN) const {
	thread_local vector<double> nh, grad, lim;
	nh.resize(M);
	for (int k = 0; k < M; k++) {
		nh[k] = N[k] / (2 * area[k]);
		dN[k] = 0;
	}
	if (scheme == 1) {
		grad.resize(3 * M);
		lim.resize(M);
		for (int k = 0; k < M; k++) {
			double g[3] = { 0, 0, 0 };
			double lo = nh[k], hi = nh[k];
			const vector<double>& Gk = G[k];
			for (size_t j = 0; j < nb[k].size(); j++) {
				double d = nh[nb[k][j]] - nh[k];
				g[0] += Gk[3 * j] * d;
				g[1] += Gk[3 * j + 1] * d;
				g[2] += Gk[3 * j + 2] * d;
				lo = min(lo, nh[nb[k][j]]);
				hi = max(hi, nh[nb[k][j]]);
			}
			// Barth-Jespersen: the reconstructed values at the edges stay between the neighbour values
			double phi = 1;
			for (int e : cellEdges[k]) {
				const Edge& ed = edges[e];
				const double* r = ed.k == k ? ed.rk : ed.rl;
				double d = g[0] * r[0] + g[1] * r[1] + g[2] * r[2];
				if (d > 1e-300) {
					phi = min(phi, (hi - nh[k]) / d);
				}
				else if (d < -1e-300) {
					phi = min(phi, (lo - nh[k]) / d);
				}
			}
			lim[k] = max(phi, 0.0);
			grad[3 * k] = g[0];
			grad[3 * k + 1] = g[1];
			grad[3 * k + 2] = g[2];
		}
	}
	for (size_t e = 0; e < edges.size(); e++) {
		const Edge& ed = edges[e];
		double ae = a[e];
		int up = ae > 0 ? ed.k : ed.l;
		double ne = nh[up];
		if (scheme == 1) {
			const double* r = ae > 0 ? ed.rk : ed.rl;
			const double* g = &grad[3 * up];
			ne += lim[up] * (g[0] * r[0] + g[1] * r[1] + g[2] * r[2]);
		}
		double F = ed.ellTilde * ae * ne;
		if (Dr > 0) {
			F -= Dr * ed.ell * (nh[ed.l] - nh[ed.k]) / ed.dist;
		}
		dN[ed.k] -= 2 * F;
		dN[ed.l] += 2 * F;
	}
}

int OrientationGrid::rotate(double* N, const double L[9], double Dr, double dt, int scheme, double cflMax) const {
	thread_local vector<double> a, N1, k1, k2, cfl;
	a.resize(edges.size());
	edgeVelocities(L, a.data());
	cfl.assign(M, 0.0);
	for (size_t e = 0; e < edges.size(); e++) {
		const Edge& ed = edges[e];
		double s = ed.ellTilde * fabs(a[e]) + Dr * ed.ell / ed.dist;
		cfl[ed.k] += s;
		cfl[ed.l] += s;
	}
	double cmax = 0;
	for (int k = 0; k < M; k++) {
		cmax = max(cmax, cfl[k] / area[k]);
	}
	if (cmax == 0) {
		return 0;
	}
	int nSub = max(1, (int)ceil(cmax * dt / cflMax));
	double h = dt / nSub;
	N1.resize(M);
	k1.resize(M);
	k2.resize(M);
	for (int sub = 0; sub < nSub; sub++) {
		rate(N, a.data(), Dr, scheme, k1.data());
		for (int k = 0; k < M; k++) {
			N1[k] = N[k] + h * k1[k];
		}
		rate(N1.data(), a.data(), Dr, scheme, k2.data());
		for (int k = 0; k < M; k++) {
			N[k] = 0.5 * (N[k] + N1[k] + h * k2[k]);
		}
	}
	return nSub;
}

void OrientationGrid::moments(const double* N, double A[6]) const {
	double c = 0;
	for (int m = 0; m < 6; m++) {
		A[m] = 0;
	}
	for (int k = 0; k < M; k++) {
		const double* pk = &p[3 * k];
		c += N[k];
		for (int m = 0; m < 6; m++) {
			A[m] += N[k] * pk[VI[m]] * pk[VJ[m]];
		}
	}
	if (c > 0) {
		for (int m = 0; m < 6; m++) {
			A[m] /= c;
		}
	}
	else {
		A[0] = A[1] = A[2] = 1.0 / 3;
		A[3] = A[4] = A[5] = 0;
	}
}

void OrientationGrid::moments4(const double* N, double A4[15]) const {
	double c = 0;
	for (int m = 0; m < 15; m++) {
		A4[m] = 0;
	}
	for (int k = 0; k < M; k++) {
		double x = p[3 * k], y = p[3 * k + 1], z = p[3 * k + 2];
		c += N[k];
		int n = 0;
		for (int nx = 4; nx >= 0; nx--) {
			for (int ny = 4 - nx; ny >= 0; ny--) {
				int nz = 4 - nx - ny;
				A4[n++] += N[k] * pow(x, nx) * pow(y, ny) * pow(z, nz);
			}
		}
	}
	if (c > 0) {
		for (int m = 0; m < 15; m++) {
			A4[m] /= c;
		}
	}
	else { // isotropic: <p_i p_j p_k p_l> = (d_ij d_kl + d_ik d_jl + d_il d_jk) / 15
		for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++) for (int l = 0; l < 3; l++) {
			A4[idx4(i, j, k, l)] = ((i == j && k == l) + (i == k && j == l) + (i == l && j == k)) / 15.0;
		}
	}
}

void OrientationGrid::contract4(const double A4[15], const double D[6], double out[6]) {
	for (int m = 0; m < 6; m++) {
		int i = VI[m], j = VJ[m];
		double s = 0;
		for (int n = 0; n < 6; n++) {
			double f = n < 3 ? 1.0 : 2.0;
			s += f * A4[idx4(i, j, VI[n], VJ[n])] * D[n];
		}
		out[m] = s;
	}
}

void OrientationGrid::isotropic(double c, double* N) const {
	double tot = 0;
	for (int k = 0; k < M; k++) {
		tot += area[k];
	}
	for (int k = 0; k < M; k++) {
		N[k] = c * area[k] / tot;
	}
}

int OrientationGrid::nearest(double x, double y, double z) const {
	int best = 0;
	double bd = -1;
	for (int k = 0; k < M; k++) {
		double d = fabs(p[3 * k] * x + p[3 * k + 1] * y + p[3 * k + 2] * z);
		if (d > bd) {
			bd = d;
			best = k;
		}
	}
	return best;
}

void OrientationGrid::bingham(const double Ain[6], double c, double* N) const {
	double tr = Ain[0] + Ain[1] + Ain[2];
	double A[6];
	for (int m = 0; m < 6; m++) {
		A[m] = tr > 0 ? Ain[m] / tr : (m < 3 ? 1.0 / 3 : 0.0);
	}
	// observables o = (xx, yy, xy, xz, yz) and the basis of the traceless B, B:pp = sum b_n phi_n
	auto obs = [](const double* q, double o[5]) {
		o[0] = q[0] * q[0];
		o[1] = q[1] * q[1];
		o[2] = q[0] * q[1];
		o[3] = q[0] * q[2];
		o[4] = q[1] * q[2];
	};
	auto basis = [](const double* q, double f[5]) {
		f[0] = q[0] * q[0] - q[2] * q[2];
		f[1] = q[1] * q[1] - q[2] * q[2];
		f[2] = 2 * q[0] * q[1];
		f[3] = 2 * q[0] * q[2];
		f[4] = 2 * q[1] * q[2];
	};
	const double target[5] = { A[0], A[1], A[3], A[4], A[5] };
	// a fully aligned A: all fibres in the nearest orientation
	{
		// largest eigenvalue by the power method on A (positive semidefinite)
		double x[3] = { 1, 0.7, 0.3 }, lam = 0;
		for (int it = 0; it < 200; it++) {
			double y[3] = { A[0] * x[0] + A[3] * x[1] + A[4] * x[2], A[3] * x[0] + A[1] * x[1] + A[5] * x[2], A[4] * x[0] + A[5] * x[1] + A[2] * x[2] };
			double n = sqrt(y[0] * y[0] + y[1] * y[1] + y[2] * y[2]);
			if (n == 0) {
				break;
			}
			for (int a = 0; a < 3; a++) {
				x[a] = y[a] / n;
			}
			lam = n;
		}
		if (lam > 1 - 1e-9) {
			int k = nearest(x[0], x[1], x[2]);
			for (int m = 0; m < M; m++) {
				N[m] = 0;
			}
			N[k] = c;
			return;
		}
	}
	vector<double> f(M);
	auto distribution = [&](const double b[5], double res[5], double J[25]) {
		double emax = -1e300;
		for (int k = 0; k < M; k++) {
			double ph[5];
			basis(&p[3 * k], ph);
			double e = 0;
			for (int n = 0; n < 5; n++) {
				e += b[n] * ph[n];
			}
			f[k] = e;
			emax = max(emax, e);
		}
		double Z = 0, mo[5] = { 0, 0, 0, 0, 0 }, mf[5] = { 0, 0, 0, 0, 0 }, mof[25] = { 0 };
		for (int k = 0; k < M; k++) {
			f[k] = area[k] * exp(f[k] - emax);
			Z += f[k];
		}
		for (int k = 0; k < M; k++) {
			double o[5], ph[5];
			obs(&p[3 * k], o);
			basis(&p[3 * k], ph);
			double wk = f[k] / Z;
			for (int m = 0; m < 5; m++) {
				mo[m] += wk * o[m];
				mf[m] += wk * ph[m];
				for (int n = 0; n < 5; n++) {
					mof[5 * m + n] += wk * o[m] * ph[n];
				}
			}
		}
		double r2 = 0;
		for (int m = 0; m < 5; m++) {
			res[m] = mo[m] - target[m];
			r2 += res[m] * res[m];
			if (J) {
				for (int n = 0; n < 5; n++) {
					J[5 * m + n] = mof[5 * m + n] - mo[m] * mf[n];
				}
			}
		}
		return r2;
	};
	double b[5] = { 0, 0, 0, 0, 0 }, res[5], J[25];
	double r2 = distribution(b, res, J);
	for (int it = 0; it < 200 && r2 > 1e-28; it++) {
		double step[5];
		for (int m = 0; m < 5; m++) {
			step[m] = -res[m];
		}
		if (!solve(5, J, step)) {
			break;
		}
		double t = 1;
		bool improved = false;
		for (int ls = 0; ls < 40; ls++) {
			double bt[5], rt[5];
			for (int n = 0; n < 5; n++) {
				bt[n] = b[n] + t * step[n];
			}
			double r2t = distribution(bt, rt, nullptr);
			if (r2t < r2) {
				for (int n = 0; n < 5; n++) {
					b[n] = bt[n];
				}
				improved = true;
				break;
			}
			t /= 2;
		}
		if (!improved) {
			break;
		}
		r2 = distribution(b, res, J);
	}
	distribution(b, res, nullptr);
	double Z = 0;
	for (int k = 0; k < M; k++) {
		Z += f[k];
	}
	for (int k = 0; k < M; k++) {
		N[k] = c * f[k] / Z;
	}
}
