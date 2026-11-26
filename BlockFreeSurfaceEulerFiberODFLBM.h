/*
 * File:   BlockFreeSurfaceEulerFiberODFLBM.h
 *
 * Orientation resolved Eulerian fibres (problemID 43, ODF-LBM): rigid spheroids (fibres r > 1, flakes r < 1) described
 * by the number of fibres N_k(x) in each of the M orientations of a geodesic grid on the half sphere
 * (OrientationGrid), instead of the orientation tensor of problemID 42. Mathematical model:
 * docs/math/model_vlakna_ODF.pdf.
 *
 * Space: for every orientation k an advection-diffusion LBM on the D3Q7 directions 0..6 of the fluid lattice,
 *   N_k = sum_i g_ik,   g^eq_ik = w_i N_k (1 + e_i . v_k / cs^2),   w_0 = 1/4, w_1..6 = 1/8, cs^2 = 1/4,
 * TRT collision, D_t = cs^2 (tau- - 1/2) from particleDiffusivity, tau+ from the magic parameter adeMagic.
 * The fibres have no inertia: v_k = u + M(p_k) (m - rho V) g, M(p) = (I / KT_perp + (1/KT_par - 1/KT_perp) p p) / mu,
 * every orientation settles with its own velocity (gliding of inclined fibres); next to walls the settling velocity
 * towards the wall is removed (as problemID 4). Walls and gas reflect the populations (no flux of fibres).
 *
 * Orientation: after the streaming, in every liquid cell, the finite volume Jeffery + Folgar-Tucker operator of
 * OrientationGrid moves fibres between the orientations (SSP-RK2, upwind or MUSCL), the change of N_k is given to
 * the populations with the weights w_i (no flux in space). sum_k N_k is conserved exactly.
 *
 * Coupling (no immersed boundary): the force of the fibres on the liquid is exactly their weight with buoyancy,
 * c (m - rho V) g (inertialess), spread as in problemID 4. Optional fibre stress (fiberStress 1 explicit, 2 implicit):
 *   sigma_f = 2 mu phi N_p (A4 : D - (A : D) I / 3),   phi = c V,   N_p = fiberParticleNumber (default r^2 / (3 ln 2r)),
 * with the exact A4 of the distribution (no closure), added to the equilibrium of the liquid (BlockFreeSurface::extraStress).
 *
 * Output: concentration c, orientation tensor A = sum N_k p p / c (orient, as problemID 42), particle velocity
 * sum N_k v_k / c. Initial state: init/concentration<tag>.txt; init/orientation<tag>.txt (A per cell, Bingham
 * distribution with that A) or init/odf<tag>.txt (M values N_k / c per cell); isotropic without the files.
 *
 * Parameters: those of problemID 4 (particleDiameter, particleDensity, particleDiffusivity, overpackDiffusivity) and
 * particleAspectRatio, orientationDiffusion (C_I), orientationLevel (s, default 2: M = 81), orientationScheme
 * (0 upwind, 1 MUSCL default), orientationCFL (0.5), adeMagic (0.25), fiberStress (0), fiberParticleNumber,
 * fiberRotation (1; 0 freezes the orientations, for tests).
 */

#ifndef BLOCKFREESURFACEEULERFIBERODFLBM_H
#define BLOCKFREESURFACEEULERFIBERODFLBM_H

#include "BlockFreeSurfaceEulerParticlesLBM.h"
#include "SpheroidOrientation.h"
#include "OrientationGrid.h"
#include <memory>

class BlockFreeSurfaceEulerFiberODFLBM : public BlockFreeSurfaceEulerParticlesLBM, public SpheroidOrientation {
public:
	std::shared_ptr<const OrientationGrid> grid;
	int M = 0;                        // number of orientations
	static constexpr int NQ = 7;      // D3Q7
	double w7[NQ];
	static constexpr double CS2 = 0.25;
	double* Nk;                       // number of fibres of the orientations, Nk[M * ind + k]
	double* tauM, * tauP;             // TRT relaxation times of the cell
	double* A4;                       // fourth moment of the cell (15 values, fibre stress only)
	std::vector<double> vs;           // settling velocity of the orientations, vs[3 k + a] (gravity of the step)
	double tauM0, magic, overpackLB, tauFront7, cflMax;
	int scheme, fiberStress, rotation;
	double fiberNp;
	bool odfFile = false;

	BlockFreeSurfaceEulerFiberODFLBM(bool isFirst, Block** blocks, int nBlock, int nBlockMax, int* blockMap, int nBi, int nBj, int nBk, int indBlock, int level, int* indAll, int* indIn, int* indBound, int collisionModel, int viscosityModel, int nf, int* ex, int* ey, int* ez, double* w, int* opp, int ni, int nj, int nk, const ParamMap& par);
	~BlockFreeSurfaceEulerFiberODFLBM();

	void readInitConcentration(int id, string simulPath) override;
	void computeInitDistributionScalar() override;
	void prepareParticleStep() override;
	void computeNewParticleVelocityField(double* distance, double* gradDistance) override;
	void propagateScalarCell(int ind) override;
	// exchange with the other level and the rotation of the orientations
	void applyExchangeCorr() override;
	void setTau() override;
	void calculConcentration() override;
	void collisionScalar() override;
	bool releaseDryCells() override;
	void collectReleased() override;
	void prolongCell(int ind, const Block* src, int sInd) override;
	void restrictCell(int ind, Block* const* src, const int* sInd) override;
	bool extraStress(int ind, const double* fneq, double tau, double sigma[6]) override;

	// settling velocities of the orientations for the current gravity
	void updateSettling();
	// velocity of the orientation k in the cell (fluid velocity seen by the fibres + settling, limited at walls)
	void fibreVelocity(int ind, int k, double v[3]) const;

private:
	bool liquid(int ind) const { return flagMap[ind] == 1 || flagMap[ind] == 3; }
};

#endif /* BLOCKFREESURFACEEULERFIBERODFLBM_H */
