#pragma once
#ifndef  TVECTOR_H
#define  TVECTOR_H

#include <cmath>

#include "tconsts.h"

class TAtom;

/**************************************************************************
 * Small 3D vector. All operations are defined inline here (instead of in a
 * separate translation unit) so that the compiler can inline them in the
 * hot loops. The arithmetic (including order of operations) is unchanged.
 **************************************************************************/
class TVector
{
  protected:
    double dX, dY, dZ;
  public:
    TVector(const double _dX=0., const double _dY=0., const double _dZ=0.): dX(_dX), dY(_dY), dZ(_dZ) {}

    double X() const {return dX;}
    double Y() const {return dY;}
    double Z() const {return dZ;}

    friend double operator*(const TVector& _tvVec1, const TVector& _tvVec2);	//scalar product
    friend TVector operator*(const double _dMul, const TVector& _tvVec);
    friend TAtom& operator+=(TAtom& _atAtom, const TVector& _vecVector);
    friend TAtom& operator-=(TAtom& _atAtom, const TVector& _vecVector);

    TVector vecCrossProd(const TVector& _tvVec) const	//v.vecCrossProd(u) returns (v x u)
    {
      return TVector(dY*_tvVec.dZ - dZ*_tvVec.dY, dZ*_tvVec.dX - dX*_tvVec.dZ, dX*_tvVec.dY - dY*_tvVec.dX);
    }
    TVector operator-() const {return TVector(-dX, -dY, -dZ);}	//unary minus
    TVector operator+(const TVector& _tvVec) const {return TVector(dX + _tvVec.dX, dY + _tvVec.dY, dZ + _tvVec.dZ);}
    TVector operator-(const TVector& _tvVec) const {return TVector(*this) + (-_tvVec);}	//binary minus
    TVector operator*(const double& _dMul) const {return TVector(dX*_dMul, dY*_dMul, dZ*_dMul);}
    TVector operator/(const double& _dDiv) const {return TVector(dX/_dDiv, dY/_dDiv, dZ/_dDiv);}
    TVector& operator+=(const TVector& _tvVec) {dX += _tvVec.dX; dY += _tvVec.dY; dZ += _tvVec.dZ; return *this;}
    TVector& operator-=(const TVector& _tvVec) {dX -= _tvVec.dX; dY -= _tvVec.dY; dZ -= _tvVec.dZ; return *this;}
    TVector& operator*=(const double& _dMul)   {dX *= _dMul; dY *= _dMul; dZ *= _dMul; return *this;}
    TVector& operator/=(const double& _dDiv)   {dX /= _dDiv; dY /= _dDiv; dZ /= _dDiv; return *this;}

    double dLength() const {return sqrt(dLength_SQR());}
    double dLength_SQR() const;	//such that: length()*length() = length_SQR()

    void Normalize() {(*this) /= dLength();}
};

inline double operator*(const TVector& _tvVec1, const TVector& _tvVec2)
{
  return _tvVec1.dX*_tvVec2.dX + _tvVec1.dY*_tvVec2.dY + _tvVec1.dZ*_tvVec2.dZ;
}

inline TVector operator*(const double _dMul, const TVector& _tvVec)
{
  return _tvVec*_dMul;
}

inline double TVector::dLength_SQR() const
{
  return (*this)*(*this);
}

#endif /*TVECTOR_H*/
