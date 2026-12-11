#pragma once
#ifndef  MAIN_H
#define  MAIN_H

#include <iostream>
#include <fstream>
#include <cstring>
#include <cstdlib>
#include <algorithm>

#include <list>

#include "tconsts.h"
#include "textutils.h"
#include "tmolecule.h"
#include "tsystem.h"

#ifdef _OPENMP
  #include <omp.h>
#endif

std::list<TMolecule> Molecules;
TSystem System;			// Flat copy of Molecules (and of all interactions), used for minimization.
double dAverageNorm;

bool   bParseArgs(int iArgC, char* ppcArgV[]);
void   DisplayInfo();

bool   bReadPDB(const std::string& _sFileName);
bool   bWritePDB(const std::string& _sFileName);

void   MakeAllExternNonbonds();
double dTotalEnergy(double& _dMolEnergy_);
bool   bMinimize();
double dGoldenMinimStep(double& _dMolEnergy_);
void   CalcAverageNorm();
bool   bShiftAllMolecules(double _dFactor);
void   SetNumThreads();

#endif /*MAIN_H*/
