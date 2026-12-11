#pragma once
#ifndef  TSYSTEM_H
#define  TSYSTEM_H

#include <list>
#include <vector>

#include "tmolecule.h"
#include "tvector.h"
#include "params.h"

/********************************************************************************
 * TSystem is a flat ("compiled") copy of the whole system, made once after all
 * molecules, bonds, angles, nonbonded pairs, H-bonds, base pairs and restraints
 * have been built. All minimization work (energies, gradients, shifts) is done
 * here, on contiguous arrays indexed by a global atom number, instead of on
 * linked lists of objects holding pointers to TAtoms.
 *
 * The physics is exactly the same as in the per-term classes (TBond, TAngle,
 * TDihedral, TImproper, TPosRestr, TElectr, TLennard, THBond, TSpring, TBasePair):
 * the formulas below are copied from them. Differences in results are only due
 * to floating-point summation order.
 *
 * Electrostatics are evaluated over all pairs of atoms on the fly (no O(N^2)
 * pair list), with a sparse list of excluded (1-2, 1-3) and scaled (1-4) pairs.
 *
 * Work is split into fixed blocks whose partial sums are added in a fixed
 * order, so results do not depend on the number of threads.
 ********************************************************************************/
class TSystem
{
  public:
    TSystem(): N(0) {}

    bool   bBuild(std::list<TMolecule>& _Molecules_);	// Make the flat copy. Call once, after all setup.
    void   WriteBack() const;				// Copy coordinates back to the TAtoms (before writing PDB).

    void   CalcGradients();				// Energy gradient of all atoms (cleared first).
    double dTotalEnergy(double& _dMolEnergy_);		// Total energy; _dMolEnergy_ gets energy without restraints.
    double dAverageNorm() const;			// Average per-atom norm of the gradient (BLOWGUARD).
    void   Shift(double _dFactor);			// x += _dFactor * gradient, for all movable atoms.

    unsigned int uGetNumberOfAtoms() const {return N;}

  private:
    TSystem(const TSystem&);
    TSystem& operator=(const TSystem&);

    // ---------------------------------------------------------------- atoms
    unsigned int N;
    std::vector<double> x, y, z;		// Coordinates
    std::vector<double> gx, gy, gz;		// Energy gradient
    std::vector<double> q, cq;			// Charge, COULOMB*charge
    std::vector<double> born;			// Born radii (USEBORN)
    std::vector<char>   movable;		// false for atoms with fixed position
    std::vector<TAtom*> AtomPtrs;		// Original atoms (for WriteBack)
    std::vector<unsigned int> MolStart;		// Index of the first atom of each molecule (+ N at the end)

    void Coords(int i, double& _x, double& _y, double& _z) const {_x = x[i]; _y = y[i]; _z = z[i];}
    TVector vecMake(int i, int j) const {return TVector(x[j] - x[i], y[j] - y[i], z[j] - z[i]);}
    double  dDist_SQR(int i, int j) const
    {
      double dX(x[i]-x[j]), dY(y[i]-y[j]), dZ(z[i]-z[j]);
      return dX*dX + dY*dY + dZ*dZ;
    }
    void AddGrad(int i, const TVector& v) {gx[i] += v.X(); gy[i] += v.Y(); gz[i] += v.Z();}
    void SubGrad(int i, const TVector& v) {gx[i] -= v.X(); gy[i] -= v.Y(); gz[i] -= v.Z();}

    // ---------------------------------------------------------------- terms
    struct TBondT     {int a, b;       BondParam p;};
    struct TAngleT    {int a, b, c;    AngleParam p;};
    struct TDihedT    {int a, b, c, d; DihedralParam p;};
    struct TImproT    {int a, b, c, d; ImproperParam p;};
    struct TPosRestrT {int a; double dKr, dX0, dY0, dZ0;};
    struct THBondT    {int parent, donor, acceptor;};
    struct TSpringT   {int a, b;       BondParam p;};
    struct TBP
    {
      std::vector<int> Idx;
      std::vector<TSpringT> Springs;
      double Xm, Ym, Zm, a, b;
      unsigned int n;
      void   CalcCenterOfMass(const TSystem& s);
      double Fit3DPlane(const TSystem& s);
      double TotalSQRDistance(const TSystem& s, double _a, double _b) const;
      double TotalSQRDistance(const TSystem& s) const;
    };

    std::vector<TBondT>     Bonds;
    std::vector<TAngleT>    Angles;
    std::vector<TDihedT>    Dihedrals;
    std::vector<TImproT>    Impropers;
    std::vector<TPosRestrT> PosRestrs;
    std::vector<THBondT>    HBonds;
    std::vector<TSpringT>   Springs;
    std::vector<TBP>        BasePairs;

    // Per-term energies (same formulas as in the corresponding classes)
    double dBondEnergy(const TBondT& t) const;
    double dAngleEnergy(const TAngleT& t) const;
    double dDihedEnergy(const TDihedT& t) const;
    double dImproEnergy(const TImproT& t) const;
    double dPosRestrEnergy(const TPosRestrT& t) const;
    double dHBondEnergy(const THBondT& t) const;
    double dSpringEnergy(const TSpringT& t) const;
    double dBasePairEnergy(const TBP& t) const;

    // Per-term gradients, written into force buffers (applied later, in fixed order)
    void BondGrad(  const TBondT& t,     TVector* F) const;	// 2 vectors
    bool AngleGrad( const TAngleT& t,    TVector* F) const;	// 3 vectors
    bool DihedGrad( const TDihedT& t,    TVector* F) const;	// 4 vectors
    bool ImproGrad( const TImproT& t,    TVector* F) const;	// 4 vectors
    void PosRestrGrad(const TPosRestrT& t, TVector* F) const;	// 1 vector
    void HBondGrad( const THBondT& t);
    void SpringGrad(const TSpringT& t);
    void BasePairGrad(TBP& t);

    std::vector<TVector> BondF, AngleF, DihedF, ImproF, PosRestrF;
    std::vector<char>    BondOK, AngleOK, DihedOK, ImproOK;	// false: term skipped (numerical guard)

    // ---------------------------------------------------------------- nonbonded
    bool bElectr, bBorn;
    // Electrostatic exceptions, CSR, both directions, sorted by j, including i itself (excluded).
    std::vector<unsigned int> ExcStart, ExcJ;
    std::vector<char>         ExcScaled;		// true: 1-4 (scaled), false: excluded
    std::vector<unsigned int> ExcFirstUpper;		// For row i: first index into ExcJ with j > i

    // Lennard-Jones pairs, CSR. Half: each pair once (row = smaller index); Full: both directions.
    std::vector<unsigned int> LJHalfStart, LJHalfJ, LJFullStart, LJFullJ;
    std::vector<double>       LJHalf6, LJHalf12, LJFull6, LJFull12;

    double dElecRowEnergy(int i) const;
    void   ElecRowGrad(int i, double& _sx, double& _sy, double& _sz) const;
    double dLJRowEnergy(int i) const;
    void   LJRowGrad(int i, double& _sx, double& _sy, double& _sz) const;

    // ---------------------------------------------------------------- work scheduling
    enum ETask {tBond, tAngle, tDihed, tImpro, tPosRestr, tRows, tNumTaskTypes};
    struct TTask {int iType; unsigned int uBegin, uEnd;};
    std::vector<TTask>  EnergyTasks, GradTasks;
    std::vector<double> TaskSums;			// Partial sums of EnergyTasks
    std::vector<double> RowGX, RowGY, RowGZ;		// Nonbonded gradient per atom
    void MakeTasks();
};

#endif /*TSYSTEM_H*/
