/************************************************************************************************************
* QRNAS: software tool for refinement of nucleic acid structures
* tsystem.cpp - flat, cache-friendly (and multithreaded) evaluation of energies and gradients.
* See include/tsystem.h for the description.
*************************************************************************************************************/

#include "tsystem.h"

#include <map>
#include <algorithm>

#ifdef _OPENMP
  #include <omp.h>
#endif

/****************************************************************************************
 * On CPUs with AVX-512, the all-pairs electrostatics use hand-written kernels based on 
 * a fast reciprocal square root (see InvSqrt8). They give the same results up to 
 * floating-point rounding, several times faster. Define QRNA_EXACT_MATH to disable them.
 ****************************************************************************************/
#if defined(__AVX512F__) && !defined(QRNA_EXACT_MATH)
  #define QRNA_AVX512_KERNELS
  #include <immintrin.h>
#endif

#if defined(__GNUC__) || defined(__clang__)
  #define QRNA_RESTRICT __restrict__
#else
  #define QRNA_RESTRICT
#endif

namespace
{
  const unsigned int uRowChunkWork = 16384u;	// Approx. number of pair evaluations per row task
  const unsigned int uTermBlock    = 256u;	// Number of covalent terms per task

  // Maps a TAtom* (pointing into some molecule's Atoms vector) to a global atom index.
  class TAtomIndexer
  {
    public:
      void AddMolecule(const TAtom* _patFirst, unsigned int _uSize, unsigned int _uStart)
      {
	if(_uSize) Bases[_patFirst] = std::make_pair(_uSize, _uStart);
      }
      int operator()(const TAtom* _pat) const
      {
	std::map<const TAtom*, std::pair<unsigned int, unsigned int> >::const_iterator I = Bases.upper_bound(_pat);
	if(I == Bases.begin()) return -1;
	--I;
	const std::ptrdiff_t d = _pat - I->first;
	if(d < 0 || d >= std::ptrdiff_t(I->second.first)) return -1;
	return int(I->second.second + d);
      }
    private:
      std::map<const TAtom*, std::pair<unsigned int, unsigned int> > Bases;
  };

  //---------------------------------------------------------------------------------------------------
  // Electrostatics of atom i (coords xi, yi, zi; COULOMB*charge cqi) with atoms j in [lo, hi).
  // Same as TElectr::dCalcEnergy() and TElectr::CalcGradients(), summed over j.
#ifdef QRNA_AVX512_KERNELS
  /**************************************************************************************************
   * 1/sqrt(r2) for 8 doubles, without the (slow) double-precision sqrt and division:
   * the hardware estimate (14 bits) refined by two Newton-Raphson steps (-> 28 -> ~53 bits).
   * The result differs from 1./sqrt(r2) only by floating-point rounding (about 1 ulp).
   **************************************************************************************************/
  inline __m512d InvSqrt8(__m512d r2)
  {
    const __m512d vThreeHalves = _mm512_set1_pd(1.5);
    r2 = _mm512_max_pd(r2, _mm512_set1_pd(1e-300));	// Coinciding atoms: avoid inf*0
    const __m512d h = _mm512_mul_pd(_mm512_set1_pd(0.5), r2);
    __m512d y = _mm512_rsqrt14_pd(r2);
    y = _mm512_mul_pd(y, _mm512_fnmadd_pd(_mm512_mul_pd(h, y), y, vThreeHalves));
    y = _mm512_mul_pd(y, _mm512_fnmadd_pd(_mm512_mul_pd(h, y), y, vThreeHalves));
    return y;
  }
  
  inline double dElecSegEnergy(const double* QRNA_RESTRICT X, const double* QRNA_RESTRICT Y,
			       const double* QRNA_RESTRICT Z, const double* QRNA_RESTRICT Q,
			       double xi, double yi, double zi, double cqi, unsigned int lo, unsigned int hi, double dEps)
  {
    const __m512d vxi = _mm512_set1_pd(xi), vyi = _mm512_set1_pd(yi), vzi = _mm512_set1_pd(zi),
		  vc  = _mm512_set1_pd(cqi/dEps);
    __m512d acc = _mm512_setzero_pd();
    unsigned int j = lo;
    for(; j + 8 <= hi; j += 8)
    {
      const __m512d dX = _mm512_sub_pd(vxi, _mm512_loadu_pd(X + j)),
		    dY = _mm512_sub_pd(vyi, _mm512_loadu_pd(Y + j)),
		    dZ = _mm512_sub_pd(vzi, _mm512_loadu_pd(Z + j));
      const __m512d r2 = _mm512_fmadd_pd(dZ, dZ, _mm512_fmadd_pd(dY, dY, _mm512_mul_pd(dX, dX)));
      acc = _mm512_fmadd_pd(_mm512_mul_pd(vc, _mm512_loadu_pd(Q + j)), InvSqrt8(r2), acc);
    }
    if(j < hi)
    {
      const __mmask8 m = __mmask8((1u << (hi - j)) - 1u);
      const __m512d dX = _mm512_sub_pd(vxi, _mm512_maskz_loadu_pd(m, X + j)),
		    dY = _mm512_sub_pd(vyi, _mm512_maskz_loadu_pd(m, Y + j)),
		    dZ = _mm512_sub_pd(vzi, _mm512_maskz_loadu_pd(m, Z + j));
      const __m512d r2 = _mm512_fmadd_pd(dZ, dZ, _mm512_fmadd_pd(dY, dY, _mm512_mul_pd(dX, dX)));
      acc = _mm512_mask3_fmadd_pd(_mm512_mul_pd(vc, _mm512_maskz_loadu_pd(m, Q + j)), InvSqrt8(r2), acc, m);
    }
    return _mm512_reduce_add_pd(acc);
  }
#else
  inline double dElecSegEnergy(const double* QRNA_RESTRICT X, const double* QRNA_RESTRICT Y,
			       const double* QRNA_RESTRICT Z, const double* QRNA_RESTRICT Q,
			       double xi, double yi, double zi, double cqi, unsigned int lo, unsigned int hi, double dEps)
  {
    double e = 0.;
    #pragma omp simd reduction(+:e)
    for(unsigned int j = lo; j < hi; ++j)
    {
      const double dX = xi - X[j], dY = yi - Y[j], dZ = zi - Z[j];
      const double dLen_SQR = dX*dX + dY*dY + dZ*dZ;
      e += (cqi*Q[j])/(sqrt(dLen_SQR)*dEps);
    }
    return e;
  }
#endif

  inline double dElecSegEnergyBorn(const double* QRNA_RESTRICT X, const double* QRNA_RESTRICT Y,
				   const double* QRNA_RESTRICT Z, const double* QRNA_RESTRICT Q,
				   const double* QRNA_RESTRICT B,
				   double xi, double yi, double zi, double cqi, double bi,
				   unsigned int lo, unsigned int hi, double dEps, double dEpsWater)
  {
    double e = 0.;
    #pragma omp simd reduction(+:e)
    for(unsigned int j = lo; j < hi; ++j)
    {
      const double dX = xi - X[j], dY = yi - Y[j], dZ = zi - Z[j];
      const double dLen_SQR = dX*dX + dY*dY + dZ*dZ;
      const double dQQ = cqi*Q[j];
      const double R1R2 = bi*B[j];
      const double dBornDist = sqrt(dLen_SQR + R1R2*exp(-dLen_SQR/(4.*R1R2)));
      e += dQQ/(sqrt(dLen_SQR)*dEps) + -dQQ*(1./dEps - 1./dEpsWater)/dBornDist;
    }
    return e;
  }

#ifdef QRNA_AVX512_KERNELS
  inline void ElecSegGrad(const double* QRNA_RESTRICT X, const double* QRNA_RESTRICT Y, 
			  const double* QRNA_RESTRICT Z, const double* QRNA_RESTRICT Q,
			  double xi, double yi, double zi, double cqi, unsigned int lo, unsigned int hi, double dEps,
			  double& _sx_, double& _sy_, double& _sz_)
  {
    const __m512d vxi = _mm512_set1_pd(xi), vyi = _mm512_set1_pd(yi), vzi = _mm512_set1_pd(zi),
		  vc  = _mm512_set1_pd(cqi/dEps);
    __m512d sx = _mm512_setzero_pd(), sy = _mm512_setzero_pd(), sz = _mm512_setzero_pd();
    unsigned int j = lo;
    for(; j + 8 <= hi; j += 8)
    {
      const __m512d vX = _mm512_sub_pd(_mm512_loadu_pd(X + j), vxi),
		    vY = _mm512_sub_pd(_mm512_loadu_pd(Y + j), vyi),
		    vZ = _mm512_sub_pd(_mm512_loadu_pd(Z + j), vzi);
      const __m512d r2 = _mm512_fmadd_pd(vZ, vZ, _mm512_fmadd_pd(vY, vY, _mm512_mul_pd(vX, vX)));
      const __m512d y  = InvSqrt8(r2);
      const __m512d c  = _mm512_mul_pd(_mm512_mul_pd(vc, _mm512_loadu_pd(Q + j)), _mm512_mul_pd(_mm512_mul_pd(y, y), y));
      sx = _mm512_fmadd_pd(vX, c, sx);
      sy = _mm512_fmadd_pd(vY, c, sy);
      sz = _mm512_fmadd_pd(vZ, c, sz);
    }
    if(j < hi)
    {
      const __mmask8 m = __mmask8((1u << (hi - j)) - 1u);
      const __m512d vX = _mm512_sub_pd(_mm512_maskz_loadu_pd(m, X + j), vxi),
		    vY = _mm512_sub_pd(_mm512_maskz_loadu_pd(m, Y + j), vyi),
		    vZ = _mm512_sub_pd(_mm512_maskz_loadu_pd(m, Z + j), vzi);
      const __m512d r2 = _mm512_fmadd_pd(vZ, vZ, _mm512_fmadd_pd(vY, vY, _mm512_mul_pd(vX, vX)));
      const __m512d y  = InvSqrt8(r2);
      const __m512d c  = _mm512_mul_pd(_mm512_mul_pd(vc, _mm512_maskz_loadu_pd(m, Q + j)), _mm512_mul_pd(_mm512_mul_pd(y, y), y));
      sx = _mm512_mask3_fmadd_pd(vX, c, sx, m);
      sy = _mm512_mask3_fmadd_pd(vY, c, sy, m);
      sz = _mm512_mask3_fmadd_pd(vZ, c, sz, m);
    }
    _sx_ += _mm512_reduce_add_pd(sx);
    _sy_ += _mm512_reduce_add_pd(sy);
    _sz_ += _mm512_reduce_add_pd(sz);
  }
#else
  inline void ElecSegGrad(const double* QRNA_RESTRICT X, const double* QRNA_RESTRICT Y, 
			  const double* QRNA_RESTRICT Z, const double* QRNA_RESTRICT Q,
			  double xi, double yi, double zi, double cqi, unsigned int lo, unsigned int hi, double dEps,
			  double& _sx_, double& _sy_, double& _sz_)
  {
    double sx = 0., sy = 0., sz = 0.;
    #pragma omp simd reduction(+:sx,sy,sz)
    for(unsigned int j = lo; j < hi; ++j)
    {
      const double vX = X[j] - xi, vY = Y[j] - yi, vZ = Z[j] - zi;
      const double dLen_SQR = vX*vX + vY*vY + vZ*vZ;
      const double c = (cqi*Q[j])/(dLen_SQR*sqrt(dLen_SQR)*dEps);
      sx += vX*c;
      sy += vY*c;
      sz += vZ*c;
    }
    _sx_ += sx;
    _sy_ += sy;
    _sz_ += sz;
  }
#endif
}

//---------------------------------------------------------------------------------------------------
//---------------------------------------------------------------------------------------------------
bool TSystem::bBuild(std::list<TMolecule>& _Molecules_)
{
  // ------------------------------------------------------------------ atoms
  N = 0;
  MolStart.clear();
  TAtomIndexer Index;
  for(std::list<TMolecule>::iterator M = _Molecules_.begin(); M != _Molecules_.end(); ++M)
  {
    MolStart.push_back(N);
    if(!M->Atoms.empty()) Index.AddMolecule(&(M->Atoms[0]), M->Atoms.size(), N);
    N += M->Atoms.size();
  }
  MolStart.push_back(N);

  x.resize(N); y.resize(N); z.resize(N);
  gx.assign(N, 0.); gy.assign(N, 0.); gz.assign(N, 0.);
  q.resize(N); cq.resize(N); born.resize(N); movable.resize(N); AtomPtrs.resize(N);
  {
    unsigned int k = 0;
    for(std::list<TMolecule>::iterator M = _Molecules_.begin(); M != _Molecules_.end(); ++M)
      for(unsigned int i = 0; i < M->Atoms.size(); ++i, ++k)
      {
	TAtom& at = M->Atoms[i];
	AtomPtrs[k] = &at;
	x[k] = at.dX; y[k] = at.dY; z[k] = at.dZ;
	q[k]  = at.dCharge;
	cq[k] = TConsts::COULOMB*at.dCharge;		// Same as in elMakeElectrPair()
	movable[k] = (at.dPosRestr > -1e-4);		// Same as in the former TMolecule::Shift()
	/**************************************************************************************
	 * Born radii. The former TMolecule::CalcBornRadii() summed corrections over j >= i,
	 * so the j == i term (distance 0) made every radius NaN, which was then replaced by
	 * the van der Waals radius. The net (and only) effect was: Born radius = vdW radius.
	 **************************************************************************************/
	born[k] = at.dGetvdWRadius();
      }
  }

  bool bRetVal = true;
  #define QRNA_IDX(_pat, _var) const int _var = Index(_pat); if(_var < 0) {bRetVal = false; continue;}

  // ------------------------------------------------------------------ covalent terms
  Bonds.clear(); Angles.clear(); Dihedrals.clear(); Impropers.clear(); PosRestrs.clear();
  for(std::list<TMolecule>::iterator M = _Molecules_.begin(); M != _Molecules_.end(); ++M)
  {
    for(std::list<TBond>::const_iterator I = M->Bonds.begin(); I != M->Bonds.end(); ++I)
    {
      QRNA_IDX(I->patAtom1, a) QRNA_IDX(I->patAtom2, b)
      TBondT t = {a, b, I->bpBondInfo};
      Bonds.push_back(t);
    }
    for(std::list<TAngle>::const_iterator I = M->Angles.begin(); I != M->Angles.end(); ++I)
    {
      QRNA_IDX(I->patAtom1, a) QRNA_IDX(I->patAtom2, b) QRNA_IDX(I->patAtom3, c)
      TAngleT t = {a, b, c, I->apAngleInfo};
      Angles.push_back(t);
    }
    for(std::list<TDihedral>::const_iterator I = M->Dihedrals.begin(); I != M->Dihedrals.end(); ++I)
    {
      QRNA_IDX(I->patAtom1, a) QRNA_IDX(I->patAtom2, b) QRNA_IDX(I->patAtom3, c) QRNA_IDX(I->patAtom4, d)
      TDihedT t = {a, b, c, d, I->dpDihedralInfo};
      Dihedrals.push_back(t);
    }
    for(std::list<TImproper>::const_iterator I = M->Impropers.begin(); I != M->Impropers.end(); ++I)
    {
      QRNA_IDX(I->patAtom1, a) QRNA_IDX(I->patAtom2, b) QRNA_IDX(I->patAtom3, c) QRNA_IDX(I->patAtom4, d)
      TImproT t = {a, b, c, d, I->ipImproperInfo};
      Impropers.push_back(t);
    }
    for(std::list<TPosRestr>::const_iterator I = M->PosRestrs.begin(); I != M->PosRestrs.end(); ++I)
    {
      QRNA_IDX(I->patAtom1, a)
      TPosRestrT t = {a, I->dKr, I->dX0, I->dY0, I->dZ0};
      PosRestrs.push_back(t);
    }
  }
  BondF.resize(2*Bonds.size());
  AngleF.resize(3*Angles.size());          AngleOK.resize(Angles.size());
  DihedF.resize(4*Dihedrals.size());       DihedOK.resize(Dihedrals.size());
  ImproF.resize(4*Impropers.size());       ImproOK.resize(Impropers.size());
  PosRestrF.resize(PosRestrs.size());

  // ------------------------------------------------------------------ H-bonds, springs, base pairs
  HBonds.clear(); Springs.clear(); BasePairs.clear();
  for(std::list<THBond>::const_iterator I = TMolecule::HBonds.begin(); I != TMolecule::HBonds.end(); ++I)
  {
    QRNA_IDX(I->patParent, p) QRNA_IDX(I->patDonor, d) QRNA_IDX(I->patAcceptor, a)
    THBondT t = {p, d, a};
    HBonds.push_back(t);
  }
  for(std::list<TSpring>::const_iterator I = TMolecule::Springs.begin(); I != TMolecule::Springs.end(); ++I)
  {
    QRNA_IDX(I->patAtom1, a) QRNA_IDX(I->patAtom2, b)
    TSpringT t = {a, b, I->bpBondInfo};
    Springs.push_back(t);
  }
  for(std::list<TBasePair>::const_iterator I = TMolecule::BasePairs.begin(); I != TMolecule::BasePairs.end(); ++I)
  {
    TBP t;
    bool bOK = true;
    for(unsigned int k = 0; k < I->AtomPtrs.size() && bOK; ++k)
    {
      const int i = Index(I->AtomPtrs[k]);
      if(i < 0) bOK = false;
      else t.Idx.push_back(i);
    }
    for(std::list<TSpring>::const_iterator J = I->BaseSprings.begin(); J != I->BaseSprings.end() && bOK; ++J)
    {
      const int a = Index(J->patAtom1), b = Index(J->patAtom2);
      if(a < 0 || b < 0) bOK = false;
      else
      {
	TSpringT s = {a, b, J->bpBondInfo};
	t.Springs.push_back(s);
      }
    }
    if(!bOK) {bRetVal = false; continue;}
    t.Xm = I->Xm; t.Ym = I->Ym; t.Zm = I->Zm; t.a = I->a; t.b = I->b; t.n = I->n;
    BasePairs.push_back(t);
  }

  // ------------------------------------------------------------------ electrostatics
  bElectr = TConsts::ELECTR;
  bBorn   = TConsts::USEBORN;
  {
    std::vector<std::vector<std::pair<unsigned int, char> > > Rows(bElectr ? N : 0);
    if(bElectr)
    {
      for(unsigned int i = 0; i < N; ++i) Rows[i].push_back(std::make_pair(i, char(0)));	// Self: excluded
      for(unsigned int k = 0; k < TMolecule::ElecExceptions.size(); ++k)
      {
	const TMolecule::TElecException& E = TMolecule::ElecExceptions[k];
	QRNA_IDX(E.patAtom1, a) QRNA_IDX(E.patAtom2, b)
	Rows[a].push_back(std::make_pair((unsigned int)b, char(E.bScaled14)));
	Rows[b].push_back(std::make_pair((unsigned int)a, char(E.bScaled14)));
      }
    }
    ExcStart.assign(1, 0u); ExcJ.clear(); ExcScaled.clear(); ExcFirstUpper.clear();
    for(unsigned int i = 0; i < Rows.size(); ++i)
    {
      std::sort(Rows[i].begin(), Rows[i].end());
      Rows[i].erase(std::unique(Rows[i].begin(), Rows[i].end()), Rows[i].end());
      ExcFirstUpper.push_back(ExcJ.size());
      for(unsigned int k = 0; k < Rows[i].size(); ++k)
      {
	if(Rows[i][k].first <= i) ExcFirstUpper.back() = ExcJ.size() + 1;
	ExcJ.push_back(Rows[i][k].first);
	ExcScaled.push_back(Rows[i][k].second);
      }
      ExcStart.push_back(ExcJ.size());
    }
  }
  std::vector<TMolecule::TElecException>().swap(TMolecule::ElecExceptions);	// Release memory

  // ------------------------------------------------------------------ Lennard-Jones
  {
    std::vector<unsigned int> CountHalf(N + 1, 0u), CountFull(N + 1, 0u);
    for(std::list<TLennard>::const_iterator I = TMolecule::Lennards.begin(); I != TMolecule::Lennards.end(); ++I)
    {
      QRNA_IDX(I->patAtom1, a) QRNA_IDX(I->patAtom2, b)
      ++CountHalf[std::min(a, b) + 1];
      ++CountFull[a + 1];
      ++CountFull[b + 1];
    }
    for(unsigned int i = 0; i < N; ++i)
    {
      CountHalf[i + 1] += CountHalf[i];
      CountFull[i + 1] += CountFull[i];
    }
    LJHalfStart = CountHalf;
    LJFullStart = CountFull;
    LJHalfJ.resize(LJHalfStart[N]); LJHalf6.resize(LJHalfStart[N]); LJHalf12.resize(LJHalfStart[N]);
    LJFullJ.resize(LJFullStart[N]); LJFull6.resize(LJFullStart[N]); LJFull12.resize(LJFullStart[N]);

    for(std::list<TLennard>::const_iterator I = TMolecule::Lennards.begin(); I != TMolecule::Lennards.end(); ++I)
    {
      QRNA_IDX(I->patAtom1, a) QRNA_IDX(I->patAtom2, b)
      const unsigned int lo = std::min(a, b), hi = std::max(a, b);
      unsigned int k = CountHalf[lo]++;
      LJHalfJ[k] = hi; LJHalf6[k] = I->LJInfo.dLJ6; LJHalf12[k] = I->LJInfo.dLJ12;
      k = CountFull[a]++;
      LJFullJ[k] = b;  LJFull6[k] = I->LJInfo.dLJ6; LJFull12[k] = I->LJInfo.dLJ12;
      k = CountFull[b]++;
      LJFullJ[k] = a;  LJFull6[k] = I->LJInfo.dLJ6; LJFull12[k] = I->LJInfo.dLJ12;
    }
  }
  std::list<TLennard>().swap(TMolecule::Lennards);	// Release memory (it is not used anymore)
  #undef QRNA_IDX

  RowGX.assign(N, 0.); RowGY.assign(N, 0.); RowGZ.assign(N, 0.);
  MakeTasks();

  if(!bRetVal) std::cerr << "Internal Error: some interactions refer to unknown atoms; they are ignored." << std::endl;
  return bRetVal;
}

//---------------------------------------------------------------------------------------------------
void TSystem::MakeTasks()
{
  EnergyTasks.clear();
  GradTasks.clear();

  // Nonbonded rows first (they are the most expensive ones).
  {
    unsigned int uBegin = 0, uWork = 0;
    for(unsigned int i = 0; i < N; ++i)
    {
      uWork += (bElectr ? N - 1 - i : 0u) + (LJHalfStart[i+1] - LJHalfStart[i]) + 1u;
      if(uWork >= uRowChunkWork || i + 1 == N)
      {
	TTask t = {tRows, uBegin, i + 1};
	EnergyTasks.push_back(t);
	uBegin = i + 1;
	uWork = 0;
      }
    }
    uBegin = 0; uWork = 0;
    for(unsigned int i = 0; i < N; ++i)
    {
      uWork += (bElectr ? N : 0u) + (LJFullStart[i+1] - LJFullStart[i]) + 1u;
      if(uWork >= uRowChunkWork || i + 1 == N)
      {
	TTask t = {tRows, uBegin, i + 1};
	GradTasks.push_back(t);
	uBegin = i + 1;
	uWork = 0;
      }
    }
  }

  const unsigned int Sizes[tRows] = {(unsigned int)Bonds.size(), (unsigned int)Angles.size(), (unsigned int)Dihedrals.size(),
                                     (unsigned int)Impropers.size(), (unsigned int)PosRestrs.size()};
  for(int iType = tBond; iType < tRows; ++iType)
    for(unsigned int uBegin = 0; uBegin < Sizes[iType]; uBegin += uTermBlock)
    {
      TTask t = {iType, uBegin, std::min(uBegin + uTermBlock, Sizes[iType])};
      EnergyTasks.push_back(t);
      GradTasks.push_back(t);
    }

  TaskSums.assign(EnergyTasks.size(), 0.);
}

//---------------------------------------------------------------------------------------------------
void TSystem::WriteBack() const
{
  for(unsigned int i = 0; i < N; ++i)
  {
    AtomPtrs[i]->dX = x[i];
    AtomPtrs[i]->dY = y[i];
    AtomPtrs[i]->dZ = z[i];
  }
}

//---------------------------------------------------------------------------------------------------
//---------------------------------------------------------------------------------------------------
double TSystem::dTotalEnergy(double& _dMolEnergy_)
{
  const int nTasks = EnergyTasks.size();

  #pragma omp parallel for schedule(dynamic, 1)
  for(int t = 0; t < nTasks; ++t)
  {
    const TTask& T = EnergyTasks[t];
    double s = 0.;
    switch(T.iType)
    {
      case tRows:
	for(unsigned int i = T.uBegin; i < T.uEnd; ++i)
	{
	  if(bElectr) s += dElecRowEnergy(i);
	  s += dLJRowEnergy(i);
	}
	break;
      case tBond:
	for(unsigned int k = T.uBegin; k < T.uEnd; ++k) s += dBondEnergy(Bonds[k]);
	break;
      case tAngle:
	for(unsigned int k = T.uBegin; k < T.uEnd; ++k) s += dAngleEnergy(Angles[k]);
	break;
      case tDihed:
	for(unsigned int k = T.uBegin; k < T.uEnd; ++k)
	{
	  double dSingleDihedEnergy = dDihedEnergy(Dihedrals[k]);
	  s += (TConsts::bIsNan(dSingleDihedEnergy) ? 0. : dSingleDihedEnergy);	// Naiive protection against numerical instabilities.
	}
	break;
      case tImpro:
	for(unsigned int k = T.uBegin; k < T.uEnd; ++k)
	{
	  double dSingleImproEnergy = dImproEnergy(Impropers[k]);
	  s += (TConsts::bIsNan(dSingleImproEnergy) ? 0. : dSingleImproEnergy);
	}
	break;
      case tPosRestr:
	for(unsigned int k = T.uBegin; k < T.uEnd; ++k)
	{
	  double dSinglePREnergy = dPosRestrEnergy(PosRestrs[k]);
	  s += (TConsts::bIsNan(dSinglePREnergy) ? 0. : dSinglePREnergy);
	}
	break;
    }
    TaskSums[t] = s;
  }

  // Partial sums are added in a fixed order: the result does not depend on the number of threads.
  double Sums[tNumTaskTypes] = {0., 0., 0., 0., 0., 0.};
  for(int t = 0; t < nTasks; ++t) Sums[EnergyTasks[t].iType] += TaskSums[t];

  double dHBondsEnergy = 0., dRestrEnergy = 0.;
  for(unsigned int k = 0; k < HBonds.size(); ++k)    dHBondsEnergy += dHBondEnergy(HBonds[k]);
  for(unsigned int k = 0; k < Springs.size(); ++k)   dRestrEnergy  += dSpringEnergy(Springs[k]);
  for(unsigned int k = 0; k < BasePairs.size(); ++k) dRestrEnergy  += dBasePairEnergy(BasePairs[k]);

  const double dMolNonbondEnergy  = Sums[tRows] + dHBondsEnergy,
	       dMolCovalentEnergy = Sums[tBond] + Sums[tAngle] + Sums[tDihed] + Sums[tImpro];

  _dMolEnergy_ = dMolNonbondEnergy + dMolCovalentEnergy;
  return (dMolCovalentEnergy + Sums[tPosRestr]) + (dMolNonbondEnergy + dRestrEnergy);
}

//---------------------------------------------------------------------------------------------------
void TSystem::CalcGradients()
{
  const int nTasks = GradTasks.size();

  #pragma omp parallel for schedule(dynamic, 1)
  for(int t = 0; t < nTasks; ++t)
  {
    const TTask& T = GradTasks[t];
    switch(T.iType)
    {
      case tRows:
	for(unsigned int i = T.uBegin; i < T.uEnd; ++i)
	{
	  double sx = 0., sy = 0., sz = 0.;
	  if(bElectr) ElecRowGrad(i, sx, sy, sz);
	  LJRowGrad(i, sx, sy, sz);
	  RowGX[i] = sx; RowGY[i] = sy; RowGZ[i] = sz;
	}
	break;
      case tBond:
	for(unsigned int k = T.uBegin; k < T.uEnd; ++k) BondGrad(Bonds[k], &BondF[2*k]);
	break;
      case tAngle:
	for(unsigned int k = T.uBegin; k < T.uEnd; ++k) AngleOK[k] = AngleGrad(Angles[k], &AngleF[3*k]);
	break;
      case tDihed:
	for(unsigned int k = T.uBegin; k < T.uEnd; ++k) DihedOK[k] = DihedGrad(Dihedrals[k], &DihedF[4*k]);
	break;
      case tImpro:
	for(unsigned int k = T.uBegin; k < T.uEnd; ++k) ImproOK[k] = ImproGrad(Impropers[k], &ImproF[4*k]);
	break;
      case tPosRestr:
	for(unsigned int k = T.uBegin; k < T.uEnd; ++k) PosRestrGrad(PosRestrs[k], &PosRestrF[k]);
	break;
    }
  }

  /**********************************************************************************************
   * Gradients are now added in the same order as in the original sequential code:
   * covalent terms (each molecule's atoms get contributions from its own terms, in list order),
   * then nonbonded pairs, H-bonds, springs and base pairs.
   **********************************************************************************************/
  std::fill(gx.begin(), gx.end(), 0.);
  std::fill(gy.begin(), gy.end(), 0.);
  std::fill(gz.begin(), gz.end(), 0.);

  for(unsigned int k = 0; k < Bonds.size(); ++k)
  {
    AddGrad(Bonds[k].a, BondF[2*k]);
    AddGrad(Bonds[k].b, BondF[2*k+1]);
  }
  for(unsigned int k = 0; k < Angles.size(); ++k)
    if(AngleOK[k])
    {
      AddGrad(Angles[k].a, AngleF[3*k]);
      AddGrad(Angles[k].c, AngleF[3*k+2]);
      AddGrad(Angles[k].b, AngleF[3*k+1]);
    }
  for(unsigned int k = 0; k < Dihedrals.size(); ++k)
    if(DihedOK[k])
    {
      AddGrad(Dihedrals[k].a, DihedF[4*k]);
      AddGrad(Dihedrals[k].b, DihedF[4*k+1]);
      AddGrad(Dihedrals[k].c, DihedF[4*k+2]);
      AddGrad(Dihedrals[k].d, DihedF[4*k+3]);
    }
  for(unsigned int k = 0; k < Impropers.size(); ++k)
    if(ImproOK[k])
    {
      AddGrad(Impropers[k].c, ImproF[4*k+2]);
      AddGrad(Impropers[k].b, ImproF[4*k+1]);
      AddGrad(Impropers[k].a, ImproF[4*k]);
      AddGrad(Impropers[k].d, ImproF[4*k+3]);
    }
  for(unsigned int k = 0; k < PosRestrs.size(); ++k)
    AddGrad(PosRestrs[k].a, PosRestrF[k]);

  for(unsigned int i = 0; i < N; ++i)
  {
    gx[i] += RowGX[i];
    gy[i] += RowGY[i];
    gz[i] += RowGZ[i];
  }

  for(unsigned int k = 0; k < HBonds.size(); ++k)    HBondGrad(HBonds[k]);
  for(unsigned int k = 0; k < Springs.size(); ++k)   SpringGrad(Springs[k]);
  for(unsigned int k = 0; k < BasePairs.size(); ++k) BasePairGrad(BasePairs[k]);
}

//---------------------------------------------------------------------------------------------------
double TSystem::dAverageNorm() const
{// Average norm of gradients. Same as the former CalcAverageNorm() and TMolecule::dAllVectorsNorm().
  double dTotalNorm = 0;
  unsigned int uN = 0;
  for(unsigned int m = 0; m + 1 < MolStart.size(); ++m)
  {
    double dMolNorm = 0.;
    for(unsigned int i = MolStart[m]; i < MolStart[m+1]; ++i)
      dMolNorm += gx[i]*gx[i] + gy[i]*gy[i] + gz[i]*gz[i];
    dTotalNorm += dMolNorm;
    uN += MolStart[m+1] - MolStart[m];
  }
  return sqrt(dTotalNorm/double(uN));
}

//---------------------------------------------------------------------------------------------------
void TSystem::Shift(double _dFactor)
{
  for(unsigned int i = 0; i < N; ++i)
    if(movable[i])
    {
      x[i] += gx[i]*_dFactor;
      y[i] += gy[i]*_dFactor;
      z[i] += gz[i]*_dFactor;
    }
}

//---------------------------------------------------------------------------------------------------
//---------------------------------------------------------------------------------------------------
double TSystem::dElecRowEnergy(int i) const
{// Electrostatic energy of atom i with all atoms j > i. Same as TElectr::dCalcEnergy(), summed.
  const double *X = &x[0], *Y = &y[0], *Z = &z[0], *Q = &q[0];
  const double xi = x[i], yi = y[i], zi = z[i], cqi = cq[i];
  const double dEps = TConsts::EpsilonRNA, dEpsWater = TConsts::EpsilonWater;

  double e = 0.;
  unsigned int lo = i + 1;
  for(unsigned int k = ExcFirstUpper[i]; k < ExcStart[i+1]; ++k)
  {
    const unsigned int j = ExcJ[k];
    e += bBorn ? dElecSegEnergyBorn(X, Y, Z, Q, &born[0], xi, yi, zi, cqi, born[i], lo, j, dEps, dEpsWater)
	       : dElecSegEnergy(X, Y, Z, Q, xi, yi, zi, cqi, lo, j, dEps);
    if(ExcScaled[k])	// 1-4 pair: scaled down (TElectr::Scale14)
    {
      const double dQQ = (cqi*q[j])/1.2;
      const double dLen_SQR = dDist_SQR(i, j);
      if(bBorn)
      {
	const double R1R2 = born[i]*born[j];
	e += dQQ/(sqrt(dLen_SQR)*dEps) +
	     -dQQ*(1./dEps - 1./dEpsWater)/sqrt(dLen_SQR + R1R2*exp(-dLen_SQR/(4.*R1R2)));
      }
      else e += dQQ/(sqrt(dLen_SQR)*dEps);
    }
    lo = j + 1;
  }
  e += bBorn ? dElecSegEnergyBorn(X, Y, Z, Q, &born[0], xi, yi, zi, cqi, born[i], lo, N, dEps, dEpsWater)
	     : dElecSegEnergy(X, Y, Z, Q, xi, yi, zi, cqi, lo, N, dEps);
  return e;
}

//---------------------------------------------------------------------------------------------------
void TSystem::ElecRowGrad(int i, double& _sx_, double& _sy_, double& _sz_) const
{// Electrostatic gradient on atom i from all atoms j != i. Same as TElectr::CalcGradients(), summed.
  const double *X = &x[0], *Y = &y[0], *Z = &z[0], *Q = &q[0];
  const double xi = x[i], yi = y[i], zi = z[i], cqi = cq[i];
  const double dEps = TConsts::EpsilonRNA;

  unsigned int lo = 0;
  for(unsigned int k = ExcStart[i]; k < ExcStart[i+1]; ++k)
  {
    const unsigned int j = ExcJ[k];
    ElecSegGrad(X, Y, Z, Q, xi, yi, zi, cqi, lo, j, dEps, _sx_, _sy_, _sz_);
    if(ExcScaled[k])
    {
      TVector vec12 = vecMake(i, j);
      double dLen_SQR = vec12.dLength_SQR();
      vec12 *= ((cqi*q[j])/1.2)/(dLen_SQR*sqrt(dLen_SQR)*dEps);
      _sx_ += vec12.X();
      _sy_ += vec12.Y();
      _sz_ += vec12.Z();
    }
    lo = j + 1;
  }
  ElecSegGrad(X, Y, Z, Q, xi, yi, zi, cqi, lo, N, dEps, _sx_, _sy_, _sz_);
}

//---------------------------------------------------------------------------------------------------
double TSystem::dLJRowEnergy(int i) const
{// Same as TLennard::dCalcEnergy(), summed over the pairs (i,j), j > i.
  const double* QRNA_RESTRICT X = &x[0];
  const double* QRNA_RESTRICT Y = &y[0];
  const double* QRNA_RESTRICT Z = &z[0];
  const unsigned int* QRNA_RESTRICT J = LJHalfJ.empty() ? NULL : &LJHalfJ[0];
  const double* QRNA_RESTRICT L6  = LJHalf6.empty()  ? NULL : &LJHalf6[0];
  const double* QRNA_RESTRICT L12 = LJHalf12.empty() ? NULL : &LJHalf12[0];
  const double xi = x[i], yi = y[i], zi = z[i];
  const double dCutoff_SQR = TConsts::CUTOFF_SQR;

  double e = 0.;
  #pragma omp simd reduction(+:e)
  for(unsigned int k = LJHalfStart[i]; k < LJHalfStart[i+1]; ++k)
  {
    const unsigned int j = J[k];
    const double dX = xi - X[j], dY = yi - Y[j], dZ = zi - Z[j];
    const double dLen_SQR = dX*dX + dY*dY + dZ*dZ;
    const double dE = L6[k] /(dLen_SQR*dLen_SQR*dLen_SQR) +
		      L12[k]/(dLen_SQR*dLen_SQR*dLen_SQR*dLen_SQR*dLen_SQR*dLen_SQR);
    e += (dLen_SQR > dCutoff_SQR) ? 0. : dE;
  }
  return e;
}

//---------------------------------------------------------------------------------------------------
void TSystem::LJRowGrad(int i, double& _sx_, double& _sy_, double& _sz_) const
{// Same as TLennard::CalcGradients(), summed over all pairs that contain atom i.
  const double* QRNA_RESTRICT X = &x[0];
  const double* QRNA_RESTRICT Y = &y[0];
  const double* QRNA_RESTRICT Z = &z[0];
  const unsigned int* QRNA_RESTRICT J = LJFullJ.empty() ? NULL : &LJFullJ[0];
  const double* QRNA_RESTRICT L6  = LJFull6.empty()  ? NULL : &LJFull6[0];
  const double* QRNA_RESTRICT L12 = LJFull12.empty() ? NULL : &LJFull12[0];
  const double xi = x[i], yi = y[i], zi = z[i];
  const double dCutoff_SQR = TConsts::CUTOFF_SQR;

  double sx = 0., sy = 0., sz = 0.;
  #pragma omp simd reduction(+:sx,sy,sz)
  for(unsigned int k = LJFullStart[i]; k < LJFullStart[i+1]; ++k)
  {
    const unsigned int j = J[k];
    const double vX = X[j] - xi, vY = Y[j] - yi, vZ = Z[j] - zi;
    const double dLen_SQR = vX*vX + vY*vY + vZ*vZ;
    const double c = (6. *L6[k] /(dLen_SQR*dLen_SQR*dLen_SQR*dLen_SQR) +
		      12.*L12[k]/(dLen_SQR*dLen_SQR*dLen_SQR*dLen_SQR*dLen_SQR*dLen_SQR*dLen_SQR));
    const double f = (dLen_SQR > dCutoff_SQR) ? 0. : c;
    sx += vX*f;
    sy += vY*f;
    sz += vZ*f;
  }
  _sx_ += sx;
  _sy_ += sy;
  _sz_ += sz;
}

//---------------------------------------------------------------------------------------------------
//---------------------------------------------------------------------------------------------------
// Covalent terms. Formulas copied from tbond.cpp, tangle.cpp, tdihed.cpp, timpro.cpp, tposrestr.cpp.
//---------------------------------------------------------------------------------------------------
double TSystem::dBondEnergy(const TBondT& t) const
{
  double dEfficientDistance = sqrt(dDist_SQR(t.a, t.b)) - t.p.dREq;
  return t.p.dKr*dEfficientDistance*dEfficientDistance;
}

//---------------------------------------------------------------------------------------------------
void TSystem::BondGrad(const TBondT& t, TVector* F) const
{
  TVector vecDirect12 = vecMake(t.a, t.b);
  double dBondLength = vecDirect12.dLength();
  vecDirect12.Normalize();

  F[0] = -((2.*(t.p.dKr)*(dBondLength - t.p.dREq)) * vecDirect12);
  F[1] =   (2.*(t.p.dKr)*(dBondLength - t.p.dREq)) * vecDirect12;
}

//---------------------------------------------------------------------------------------------------
double TSystem::dAngleEnergy(const TAngleT& t) const
{
  TVector vLeft  = vecMake(t.b, t.a),
	  vRight = vecMake(t.b, t.c);
  vLeft.Normalize();
  vRight.Normalize();

  double  dProduct = vLeft*vRight;
  if(     dProduct >  1.) dProduct =  1.;
  else if(dProduct < -1.) dProduct = -1.;

  const double dValue = acos(dProduct);
  double dThetaEfficient = dValue - t.p.dThetaEq*TConsts::PI/180.;
  return t.p.dKTheta*dThetaEfficient*dThetaEfficient;
}

//---------------------------------------------------------------------------------------------------
bool TSystem::AngleGrad(const TAngleT& t, TVector* F) const
{
  TVector vecDirect21 = vecMake(t.b, t.a),
	  vecDirect23 = vecMake(t.b, t.c);

  double dLen21 = vecDirect21.dLength(),
	 dLen23 = vecDirect23.dLength();

  vecDirect21 = vecDirect21/dLen21;
  vecDirect23 = vecDirect23/dLen23;

  double  dCosTheta = vecDirect21*vecDirect23;
  if(     dCosTheta > 1. ) dCosTheta = 1.;
  else if(dCosTheta < -1.) dCosTheta = -1.;

  double dEnergyDepth = 2.*t.p.dKTheta*(acos(dCosTheta) - t.p.dThetaEq*TConsts::PI/180.),
	 dSinTheta = (vecDirect21.vecCrossProd(vecDirect23)).dLength();

  if(fabs(dSinTheta) < 0.00001 || TConsts::bIsNan(dSinTheta)) return false;	// Protection against numerical instabilities.

  TVector vecGrad1 = ((vecDirect21*vecDirect23)*vecDirect21 - vecDirect23)/dLen21,
	  vecGrad3 = ((vecDirect21*vecDirect23)*vecDirect23 - vecDirect21)/dLen23;

  vecGrad1 *= dEnergyDepth/dSinTheta;
  vecGrad3 *= dEnergyDepth/dSinTheta;

  F[0] = vecGrad1;
  F[2] = vecGrad3;
  F[1] = -(vecGrad1 + vecGrad3);		// Newton's 3rd law ;)
  return true;
}

//---------------------------------------------------------------------------------------------------
double TSystem::dDihedEnergy(const TDihedT& t) const
{
  TVector vec12 = vecMake(t.a, t.b),
	  vec23 = vecMake(t.b, t.c),
	  vec34 = vecMake(t.c, t.d);

  TVector vecNormal123 = vec12.vecCrossProd(vec23),
	  vecNormal234 = vec23.vecCrossProd(vec34);
  vecNormal123.Normalize();
  vecNormal234.Normalize();

  double  dCosPhi = vecNormal123*vecNormal234;
  if(     dCosPhi >  1.) dCosPhi =  1.;
  else if(dCosPhi < -1.) dCosPhi = -1.;

  const double dValue = acos(dCosPhi) * (vec23*(vecNormal123.vecCrossProd(vecNormal234)) >= 0. ? 1.:-1.);
  return t.p.dKI/double(t.p.iDiv)*(1.+cos(t.p.dPN*dValue
	    -t.p.dPhase*TConsts::PI/180.));
}

//---------------------------------------------------------------------------------------------------
bool TSystem::DihedGrad(const TDihedT& t, TVector* F) const
{
  TVector vec12 = vecMake(t.a, t.b),
	  vec23 = vecMake(t.b, t.c),
	  vec34 = vecMake(t.c, t.d);

  TVector vecNormal123 = vec12.vecCrossProd(vec23),
	  vecNormal234 = vec23.vecCrossProd(vec34);

  double dLen123 = vecNormal123.dLength(),
	 dLen234 = vecNormal234.dLength();

  vecNormal123 /= dLen123;
  vecNormal234 /= dLen234;

  double dPhi = acos(vecNormal123*vecNormal234) * (vec23*(vecNormal123.vecCrossProd(vecNormal234)) >= 0. ? 1.:-1.);
  double dSinPhi = sin(dPhi);

  if(fabs(dSinPhi) < 0.00001 || TConsts::bIsNan(dSinPhi)) return false;	// Protection against numerical instabilities.

  double dEnergyDepth = t.p.dKI*t.p.dPN*sin(dPhi*t.p.dPN-t.p.dPhase*TConsts::PI/180.)/
			  (double(t.p.iDiv)*dSinPhi);

  TVector a = (-vecNormal234 + vecNormal123*cos(dPhi))/dLen123,
	  b = (-vecNormal123 + vecNormal234*cos(dPhi))/dLen234;

  F[0] = dEnergyDepth*(vec23.vecCrossProd(a));
  F[1] = dEnergyDepth*(a.vecCrossProd(vec12 + vec23) + vec34.vecCrossProd(b));
  F[2] = dEnergyDepth*(b.vecCrossProd(vec23 + vec34) + vec12.vecCrossProd(a));
  F[3] = dEnergyDepth*(vec23.vecCrossProd(b));
  return true;
}

//---------------------------------------------------------------------------------------------------
double TSystem::dImproEnergy(const TImproT& t) const
{
  TVector vec12 = vecMake(t.c, t.a),
	  vec23 = vecMake(t.a, t.b),
	  vec34 = vecMake(t.b, t.d);

  TVector vecNormal123 = vec12.vecCrossProd(vec23),
	  vecNormal234 = vec23.vecCrossProd(vec34);
  vecNormal123.Normalize();
  vecNormal234.Normalize();

  double  dCosPhi = vecNormal123*vecNormal234;
  if(     dCosPhi >  1.) dCosPhi =  1.;
  else if(dCosPhi < -1.) dCosPhi = -1.;

  const double dValue = acos(dCosPhi) * (vec23*(vecNormal123.vecCrossProd(vecNormal234)) >= 0. ? 1.:-1.);
  return t.p.dKI*(1.+cos(t.p.dPN*dValue
	    -t.p.dPhase*TConsts::PI/180.));
}

//---------------------------------------------------------------------------------------------------
bool TSystem::ImproGrad(const TImproT& t, TVector* F) const
{
  TVector vec12 = vecMake(t.c, t.a),
	  vec23 = vecMake(t.a, t.b),
	  vec34 = vecMake(t.b, t.d);

  TVector vecNormal123 = vec12.vecCrossProd(vec23),
	  vecNormal234 = vec23.vecCrossProd(vec34);

  double dLen123 = vecNormal123.dLength(),
	 dLen234 = vecNormal234.dLength();

  vecNormal123 /= dLen123;
  vecNormal234 /= dLen234;

  double dPhi = acos(vecNormal123*vecNormal234) * (vec23*(vecNormal123.vecCrossProd(vecNormal234)) >= 0. ? 1.:-1.);
  double dSinPhi = sin(dPhi);

  if(fabs(dSinPhi) < 0.00001 || TConsts::bIsNan(dSinPhi)) return false;	// Protection against numerical instabilities.

  double dEnergyDepth = t.p.dKI*t.p.dPN*sin(dPhi*t.p.dPN-
			  t.p.dPhase*TConsts::PI/180.)/dSinPhi;

  TVector a = (-vecNormal234 + vecNormal123*cos(dPhi))/dLen123,
	  b = (-vecNormal123 + vecNormal234*cos(dPhi))/dLen234;

  F[2] = dEnergyDepth*(vec23.vecCrossProd(a));
  F[1] = dEnergyDepth*(a.vecCrossProd(vec12 + vec23) + vec34.vecCrossProd(b));
  F[0] = dEnergyDepth*(b.vecCrossProd(vec23 + vec34) + vec12.vecCrossProd(a));
  F[3] = dEnergyDepth*(vec23.vecCrossProd(b));
  return true;
}

//---------------------------------------------------------------------------------------------------
double TSystem::dPosRestrEnergy(const TPosRestrT& t) const
{
  double dX(x[t.a]-t.dX0), dY(y[t.a]-t.dY0), dZ(z[t.a]-t.dZ0);
  double dEfficientDistance = sqrt(dX*dX + dY*dY + dZ*dZ);
  return t.dKr*dEfficientDistance*dEfficientDistance;
}

//---------------------------------------------------------------------------------------------------
void TSystem::PosRestrGrad(const TPosRestrT& t, TVector* F) const
{
  F[0] = -(2.*t.dKr*TVector(t.dX0 - x[t.a], t.dY0 - y[t.a], t.dZ0 - z[t.a]));
}

//---------------------------------------------------------------------------------------------------
//---------------------------------------------------------------------------------------------------
// H-bonds, springs and base pairs. Formulas copied from thbond.cpp, tspring.cpp and tbasepair.cpp.
//---------------------------------------------------------------------------------------------------
double TSystem::dHBondEnergy(const THBondT& t) const
{
  const double dK = THBond::dK, dXiR = THBond::dXiR, dXiTheta = THBond::dXiTheta, dREq = THBond::dREq;

  // THBond::dCosTheta()
  TVector vLeft  = vecMake(t.donor, t.parent),
	  vRight = vecMake(t.donor, t.acceptor);
  vLeft.Normalize();
  vRight.Normalize();
  double dCosAngle = vLeft*vRight;
  if     (dCosAngle >  1.) dCosAngle =  1.;
  else if(dCosAngle < -1.) dCosAngle = -1.;

  const double dLength = sqrt(dDist_SQR(t.donor, t.acceptor));
  return -dK*exp(-dXiR*(dLength-dREq)*(dLength-dREq) - dXiTheta*dCosAngle);
}

//---------------------------------------------------------------------------------------------------
void TSystem::HBondGrad(const THBondT& t)
{
  const double dK = THBond::dK, dXiR = THBond::dXiR, dXiTheta = THBond::dXiTheta, dREq = THBond::dREq;

  TVector vecNorm21 = vecMake(t.donor, t.parent),
	  vecNorm23 = vecMake(t.donor, t.acceptor);
  double dLen21 = vecNorm21.dLength(),
	 dLen23 = vecNorm23.dLength();

  vecNorm21 = vecNorm21/dLen21;	// Normalize by hand.
  vecNorm23 = vecNorm23/dLen23;

  // THBond::dCosTheta()
  TVector vLeft  = vecMake(t.donor, t.parent),
	  vRight = vecMake(t.donor, t.acceptor);
  vLeft.Normalize();
  vRight.Normalize();
  double dCosAngle = vLeft*vRight;
  if     (dCosAngle >  1.) dCosAngle =  1.;
  else if(dCosAngle < -1.) dCosAngle = -1.;

  // Whoooah:
  double dEnergyDepth = -dK*exp(-dXiR*(dLen23-dREq)*(dLen23-dREq) - dXiTheta*dCosAngle);
  TVector vecGrad1 = -dXiTheta*((vecNorm21*vecNorm23)*vecNorm21 - vecNorm23)/dLen21,
	  vecGrad2 =  dXiTheta*((vecNorm21*vecNorm23)*vecNorm21 - vecNorm23)/dLen21
		     +dXiTheta*((vecNorm21*vecNorm23)*vecNorm23 - vecNorm21)/dLen23
		     +2.*dXiR*(dLen23 - dREq)*(vecNorm21*vecNorm23-1.)*vecNorm23,
	  vecGrad3 = -2.*dXiR*(dLen23 - dREq)*(vecNorm21*vecNorm23-1.)*vecNorm23
		     -dXiTheta*((vecNorm21*vecNorm23)*vecNorm23 - vecNorm21)/dLen23;

  if(TConsts::bIsNan((vecGrad1 + vecGrad2 + vecGrad3).dLength())) return;	// Protection against numerical instabilities.

  SubGrad(t.parent,   dEnergyDepth*vecGrad1);
  SubGrad(t.donor,    dEnergyDepth*vecGrad2);
  SubGrad(t.acceptor, dEnergyDepth*vecGrad3);
}

//---------------------------------------------------------------------------------------------------
double TSystem::dSpringEnergy(const TSpringT& t) const
{
  double dEfficientDistance = sqrt(dDist_SQR(t.a, t.b)) - t.p.dREq;
  return t.p.dKr*dEfficientDistance*dEfficientDistance;
}

//---------------------------------------------------------------------------------------------------
void TSystem::SpringGrad(const TSpringT& t)
{
  TVector vecDirect12 = vecMake(t.a, t.b);
  double dBondLength = vecDirect12.dLength();
  vecDirect12.Normalize();

  SubGrad(t.a, (2.*(t.p.dKr)*(dBondLength - t.p.dREq)) * vecDirect12);
  AddGrad(t.b, (2.*(t.p.dKr)*(dBondLength - t.p.dREq)) * vecDirect12);
}

//---------------------------------------------------------------------------------------------------
double TSystem::dBasePairEnergy(const TBP& t) const
{
  double dEnergy = TBasePair::dK*t.TotalSQRDistance(*this);
  for(unsigned int k = 0; k < t.Springs.size(); ++k)
    dEnergy += dSpringEnergy(t.Springs[k]);

  return (TConsts::bIsNan(dEnergy)) ? 0. : dEnergy;
}

//---------------------------------------------------------------------------------------------------
void TSystem::BasePairGrad(TBP& t)
{
  const double dK = TBasePair::dK;
  const double &a = t.a, &b = t.b;
  t.Fit3DPlane(*this);

  if(!TConsts::bIsNan(a) && !TConsts::bIsNan(b))
    for(unsigned int i = 0; i < t.Idx.size(); ++i)
    {
      double xk, yk, zk;
      Coords(t.Idx[i], xk, yk, zk);
      xk -= t.Xm;		// Reduced coords
      yk -= t.Ym;
      zk -= t.Zm;
      AddGrad(t.Idx[i], (2.*dK*(a*xk + b*yk + zk)/(a*a + b*b + 1.))*TVector(a, b, 1.));
    }

  for(unsigned int k = 0; k < t.Springs.size(); ++k)
    SpringGrad(t.Springs[k]);
}

//---------------------------------------------------------------------------------------------------
void TSystem::TBP::CalcCenterOfMass(const TSystem& s)
{// It's not precisely the center of mass (because atoms have no masses) but rather geometrical center.
  Xm = 0., Ym = 0., Zm = 0.;
  for(unsigned int i = 0; i < n; ++i)
  {
    double Xk, Yk, Zk;
    s.Coords(Idx[i], Xk, Yk, Zk);
    Xm += Xk;
    Ym += Yk;
    Zm += Zk;
  }
  Xm /= double(n);	// Mean coordinates
  Ym /= double(n);
  Zm /= double(n);
}

//---------------------------------------------------------------------------------------------------
double TSystem::TBP::TotalSQRDistance(const TSystem& s, double _a, double _b) const
{// Returns sum of distances of all atoms from the plane given by numbers {a, b}, and containing the center of mass
  double SumDelta = 0.;
  for(unsigned int i = 0; i < n; ++i)
  {
    double xk, yk, zk;
    s.Coords(Idx[i], xk, yk, zk);
    xk -= Xm;		// Reduced coords
    yk -= Ym;
    zk -= Zm;
    SumDelta += (_a*xk + _b*yk + zk)*(_a*xk + _b*yk + zk);
  }
  return SumDelta/(_a*_a + _b*_b + 1.);
}

//---------------------------------------------------------------------------------------------------
double TSystem::TBP::TotalSQRDistance(const TSystem& s) const
{// Same thing as above, but overloaded without arguments (uses this->a and this->b instead of _a and _b)
  double SumDelta = 0.;
  for(unsigned int i = 0; i < n; ++i)
  {
    double xk, yk, zk;
    s.Coords(Idx[i], xk, yk, zk);
    xk -= Xm;		// Reduced coords
    yk -= Ym;
    zk -= Zm;
    SumDelta += (a*xk + b*yk + zk)*(a*xk + b*yk + zk);
  }
  return SumDelta/(a*a + b*b + 1.);
}

//---------------------------------------------------------------------------------------------------
double TSystem::TBP::Fit3DPlane(const TSystem& sys)
{/******************************************************************************************************
 * Returns the same as TotalSQRDistance(), but for optimal {a, b} (also calculates the optimal {a, b}
 * and stores them as this->a and this->b). It's a solution to 3rd degree polynomial.
 * Save your time and don't stare at this for too long.
 ******************************************************************************************************/
  CalcCenterOfMass(sys);
  
  double Sxx = 0., Syy = 0., Szz = 0., Sxy = 0., Sxz = 0., Syz = 0.;
  const unsigned int n = Idx.size();  
  for(unsigned int i = 0; i < n; ++i)
  {
    double xk, yk, zk;
    sys.Coords(Idx[i], xk, yk, zk);
    xk -= Xm;		// Reduced coords
    yk -= Ym;
    zk -= Zm;
    
    Sxx += xk*xk;
    Syy += yk*yk;
    Szz += zk*zk;
    Sxy += xk*yk;
    Sxz += xk*zk;
    Syz += yk*zk;
  }
  
  const double c0 = Syz*(Sxy*Sxy - Sxz*Sxz) + Sxy*Sxz*(Szz - Syy),
	       c1 = Sxy*Sxy*Sxy + Sxy*(Sxz*Sxz - 2.*Syz*Syz - Szz*Szz) + Sxy*(Sxx*Szz + Syy*Szz - Sxx*Syy) + 
		    Sxz*Syz*(Syy + Szz - 2.*Sxx),
	       c2 = Syz*Syz*Syz + Syz*(Sxz*Sxz - 2.*Sxy*Sxy - Sxx*Sxx) + Syz*(Sxx*Szz + Sxx*Syy - Syy*Szz) +
		    Sxy*Sxz*(Sxx + Syy - 2.*Szz),
	       c3 = Sxy*(Syz*Syz - Sxz*Sxz) + Sxz*Syz*(Sxx - Syy);

  const double r = c2/c3,
	       s = c1/c3,
	       t = c0/c3;
  
  const double p = s - r*r/3.,
	       q = 2.*r*r*r/27. - r*s/3. + t,
	       R = q*q/4. + p*p*p/27.;

  double SumDelta;	// Sum over all AtomPtrs of squared distances to the plane
  
  if(R >= 0.)
  {
    a = -r/3. + pow(-q/2. + sqrt(R), 0.333333333) + pow(-q/2. - sqrt(R), 0.333333333);
    b = (Sxy*Syz*a*a + (Syz*Syz - Sxy*Sxy)*a - Sxy*Syz)/
	((Syz*(Sxx - Syy) - Sxy*Sxz)*a + Sxy*(Syy - Szz) + Sxz*Syz);
    SumDelta = TotalSQRDistance(sys, a, b);
  }
  else
  {
    const double rho = sqrt(-p*p*p/27.),
		 phi = acos(-q/(2.*rho));
    
    const double a1 = -r/3. + 2.*pow(rho, 0.333333333)*cos(phi/3.),
		 a2 = -r/3. + 2.*pow(rho, 0.333333333)*cos((phi + 2.*TConsts::PI)/3.),
		 a3 = -r/3. + 2.*pow(rho, 0.333333333)*cos((phi + 4.*TConsts::PI)/3.);
		 
    const double b1 = (Sxy*Syz*a1*a1 + (Syz*Syz - Sxy*Sxy)*a1 - Sxy*Syz)/
		      ((Syz*(Sxx - Syy) - Sxy*Sxz)*a1 + Sxy*(Syy - Szz) + Sxz*Syz),
		 b2 = (Sxy*Syz*a2*a2 + (Syz*Syz - Sxy*Sxy)*a2 - Sxy*Syz)/
		      ((Syz*(Sxx - Syy) - Sxy*Sxz)*a2 + Sxy*(Syy - Szz) + Sxz*Syz),
		 b3 = (Sxy*Syz*a3*a3 + (Syz*Syz - Sxy*Sxy)*a3 - Sxy*Syz)/
		      ((Syz*(Sxx - Syy) - Sxy*Sxz)*a3 + Sxy*(Syy - Szz) + Sxz*Syz);
		 
    const double SumDelta1 = TotalSQRDistance(sys, a1, b1),
		 SumDelta2 = TotalSQRDistance(sys, a2, b2),
		 SumDelta3 = TotalSQRDistance(sys, a3, b3);
		 
    a = a1, b = b1; SumDelta = SumDelta1;
    if(SumDelta2 < SumDelta1) {a = a2; b = b2; SumDelta = SumDelta2;}
    if(SumDelta3 < SumDelta1 && SumDelta3 < SumDelta2) {a = a3; b = b3; SumDelta = SumDelta3;}
  } 

/*// If you need the explicit equation for the plane: A*x + B*y + C*z + 1 = 0
  double lambda = 0.;
  for(unsigned int i = 0; i < n; ++i)
  {
    double Xk, Yk, Zk;
    AtomPtrs[i]->GetCoords(Xk, Yk, Zk);
    lambda += a*Xk + b*Yk + Zk;
  }
  lambda /= double(n);
  
  double A = -a/lambda,
	 B = -b/lambda,
	 C = -1./lambda;*/
  
  return SumDelta;  
}
//---------------------------------------------------------------------------------------------------
