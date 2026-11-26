/*
 * File:   OrientationGrid.h
 *
 * Discretisation of the orientation space of fibres (spheroids) for the orientation resolved Eulerian model
 * (problemID 43, BlockFreeSurfaceEulerFiberODFLBM). Independent of the blocks, so it can be tested alone.
 *
 * Grid: icosahedron subdivided s times (every triangle into four, new vertices projected to the sphere),
 * V = 10 4^s + 2 vertices forming antipodal pairs. The control volumes are the dual (Voronoi) cells S_k.
 * A fibre has no head and tail (n(p) = n(-p)), so only one vertex of each pair is kept:
 *   M = V / 2 = 5 4^s + 1 orientations (6, 21, 81, 321, 1281 for s = 0..4),
 *   N_k = number of fibres (per cell) with the orientation in S_k or -S_k,   c = sum_k N_k.
 * For s >= 1 the axes +-x, +-y, +-z are vertices (midpoints of the icosahedron edges).
 *
 * Rotation (finite volumes on the sphere), with the velocity gradient L_ab = du_a/dx_b, D, W its symmetric and
 * antisymmetric parts, lambda = (r^2 - 1) / (r^2 + 1), Jeffery  dp/dt = W p + lambda (D p - (p.D.p) p), rotary
 * diffusion D_r = C_I gamma, gamma = sqrt(2 D:D) (Folgar-Tucker):
 *   dN_k/dt = -2 sum_{edges e of S_k} (F^a_e + F^d_e),      n_k = N_k / (2 |S_k|)  (fibres per steradian)
 *   F^a_e = l~_e a_e n_e,   a_e = nu_e . (W + lambda D) . q_e = sum_ab L_ab beta^e_ab,   l~_e = 2 sin(l_e / 2)
 *   F^d_e = -D_r l_e (n_l - n_k) / d_e
 * nu_e is the normal of the edge (constant along the Voronoi arc, which lies on the great circle bisecting p_k and
 * p_l), q_e its midpoint, l_e its length and d_e the angle between p_k and p_l. The radial term of Jeffery does not
 * cross the edge (nu_e . p = 0 on it) and the rest is linear in p, so l~_e a_e is the exact integral of the normal
 * velocity along the arc: a uniform distribution stays uniform in a rigid rotation to round-off.
 * Edge value n_e: upwind, or MUSCL (least squares gradient in the tangent plane, Barth-Jespersen limiter).
 * Time: SSP-RK2 (Heun) with sub-steps keeping CFL_k = dt / |S_k| sum_e (l~ |a| + D_r l / d) <= cflMax.
 * Every flux leaves one cell and enters the other, so sum_k N_k is conserved exactly.
 *
 * Moments: A = sum N_k p_k p_k / c (exact second moment of the discrete distribution), A4 = sum N_k p p p p / c.
 * Initial distribution: isotropic N_k ~ |S_k| (A = I/3 exactly) or Bingham psi ~ exp(B : p p) matching a given A.
 */

#ifndef ORIENTATIONGRID_H
#define ORIENTATIONGRID_H

#include <vector>
#include <memory>

class OrientationGrid {
public:
	struct Edge {
		int k, l;          // cells (representatives) from k to l
		double ellTilde;   // 2 sin(l / 2), exact integral of p along the arc divided by |q|
		double ell;        // length of the Voronoi arc
		double dist;       // angle between the generators
		double beta[9];    // a_e = sum_ab L[3a + b] beta[3a + b]
		double rk[3], rl[3]; // q_e - p (MUSCL reconstruction) in the frame of the representatives of k and l
	};

	int level = 0;                 // subdivision s
	int M = 0;                     // number of orientations
	double lambda = 0;             // Jeffery shape factor
	std::vector<double> p;         // representatives p[3 k + a]
	std::vector<double> area;      // |S_k| on the full sphere (sum over k = 2 pi, the cell S_k u -S_k has 2 |S_k|)
	std::vector<Edge> edges;       // one edge per antipodal pair of Voronoi edges
	std::vector<std::vector<int> > cellEdges; // edges of the cell k (k is their k or their l)
	// least squares gradient of n at p_k: grad = sum_j G[k][3 j + a] (n_{nb[k][j]} - n_k)
	std::vector<std::vector<int> > nb;
	std::vector<std::vector<double> > G;

	// geodesic grid of the level s (0..5) for the shape factor lambda
	static std::shared_ptr<const OrientationGrid> get(int s, double lambda);
	OrientationGrid(int s, double lambda);

	// a_e of all edges for the velocity gradient L (a has edges.size() values)
	void edgeVelocities(const double L[9], double* a) const;
	// one step dt of the rotation: N (M values) is replaced. scheme 0 upwind, 1 MUSCL; returns the number of sub-steps
	int rotate(double* N, const double L[9], double Dr, double dt, int scheme, double cflMax) const;
	// dN/dt of the rotation operator (a from edgeVelocities)
	void rate(const double* N, const double* a, double Dr, int scheme, double* dN) const;

	// A = sum N_k p p / sum N_k (xx, yy, zz, xy, xz, yz); I/3 without fibres
	void moments(const double* N, double A[6]) const;
	// fourth moment, 15 components A4[idx4(i, j, k, l)] (fully symmetric)
	void moments4(const double* N, double A4[15]) const;
	static int idx4(int i, int j, int k, int l);
	// A4 : D for a symmetric D (xx, yy, zz, xy, xz, yz)
	static void contract4(const double A4[15], const double D[6], double out[6]);

	// isotropic distribution of c fibres
	void isotropic(double c, double* N) const;
	// Bingham distribution psi_k ~ |S_k| exp(B : p_k p_k) of c fibres whose discrete A equals the given A (Newton);
	// A outside of the reachable set (sharper than the grid) gives the closest distribution found
	void bingham(const double A[6], double c, double* N) const;
	// index of the representative closest to the direction (x, y, z)
	int nearest(double x, double y, double z) const;
};

#endif /* ORIENTATIONGRID_H */
