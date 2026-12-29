/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
**                                                                    **
** (C) Copyright 1999, The Regents of the University of California    **
** All Rights Reserved.                                               **
**                                                                    **
** Commercial use of this program without express permission of the   **
** University of California, Berkeley, is strictly prohibited.  See   **
** file 'COPYRIGHT'  in main directory for information on usage and   **
** redistribution,  and for a DISCLAIMER OF ALL WARRANTIES.           **
**                                                                    **
** Developed by:                                                      **
**   Frank McKenna (fmckenna@ce.berkeley.edu)                         **
**   Gregory L. Fenves (fenves@ce.berkeley.edu)                       **
**   Filip C. Filippou (filippou@ce.berkeley.edu)                     **
**                                                                    **
** ****************************************************************** */

// Description: This file contains the implementation of BlockEigenSolver.

#include <BlockEigenSolver.h>
#include <ArpackSOE.h>
#include <ArpackSolver.h>
#include <LinearSOE.h>
#include <AnalysisModel.h>
#include <DOF_GrpIter.h>
#include <DOF_Group.h>
#include <FE_EleIter.h>
#include <FE_Element.h>
#include <Channel.h>
#include <ID.h>
#include <classTags.h>
#include <OPS_Globals.h>

#include <math.h>
#include <algorithm>

// orders of process 0 to the others
enum {MASS_CHECK, MASS_PRODUCT, SOLVE, DONE, USE_ARPACK, FAILED};

static const int NUM_SPARE = 4;             // vectors in addition to the modes
static const double TOLERANCE = 1.0e-4;     // relative error of a mode, its square for an eigenvalue
static const double NOTHING_NEW = 1.0e-12;  // squared length of what is left of a unit vector

#ifdef _WIN32
#define dgemm_ DGEMM
#define dsyevx_ DSYEVX
#endif

extern "C" int dgemm_(char *transa, char *transb, int *m, int *n, int *k, double *alpha,
		      double *a, int *lda, double *b, int *ldb, double *beta, double *c, int *ldc);

extern "C" int dsyevx_(char *jobz, char *range, char *uplo, int *n, double *a, int *lda,
		       double *vl, double *vu, int *il, int *iu, double *abstol, int *m,
		       double *w, double *z, int *ldz, double *work, int *lwork, int *iwork,
		       int *ifail, int *info);

// C = alpha*A*B + beta*C or, with transA, C = alpha*A'*B + beta*C
static void
multiply(bool transA, int m, int n, int k, double alpha, const double *A, int lda,
	 const double *B, int ldb, double beta, double *C, int ldc)
{
  char ta = transA ? 'T' : 'N';
  char tb = 'N';
  if (m > 0 && n > 0)
    dgemm_(&ta, &tb, &m, &n, &k, &alpha, const_cast<double *>(A), &lda,
	   const_cast<double *>(B), &ldb, &beta, C, &ldc);
}

// eigenvalues, in ascending order, and eigenvectors of a small symmetric matrix
static int
symmetricEigen(std::vector<double> A, int n, std::vector<double> &w, std::vector<double> &Z)
{
  for (int j=0; j<n; j++)
    for (int i=0; i<j; i++)
      A[i + j*n] = 0.5*(A[i + j*n] + A[j + i*n]);

  char jobz = 'V', range = 'A', uplo = 'U';
  double vl = 0.0, vu = 0.0, abstol = 0.0;
  int il = 0, iu = 0, m = 0, info = 0;
  int lwork = 40*n;
  std::vector<double> work(lwork);
  std::vector<int> iwork(5*n), ifail(n);
  w.assign(n, 0.0);
  Z.assign((size_t)n*n, 0.0);

  dsyevx_(&jobz, &range, &uplo, &n, &A[0], &n, &vl, &vu, &il, &iu, &abstol, &m,
	  &w[0], &Z[0], &n, &work[0], &lwork, &iwork[0], &ifail[0], &info);

  return (info == 0 && m == n) ? 0 : -1;
}

// add numNew rows and columns to an n x n matrix. columns: all rows of the new columns,
// rows: the old columns of the new rows, transposed. Without them the matrix is symmetric
static void
enlarge(std::vector<double> &A, int n, int numNew, const std::vector<double> &columns,
	const std::vector<double> *rows = 0)
{
  int numAll = n + numNew;
  std::vector<double> larger((size_t)numAll*numAll);
  for (int j=0; j<n; j++)
    for (int i=0; i<n; i++)
      larger[i + (size_t)j*numAll] = A[i + (size_t)j*n];
  for (int j=0; j<numNew; j++)
    for (int i=0; i<numAll; i++) {
      double value = columns[i + (size_t)j*numAll];
      larger[i + (size_t)(n+j)*numAll] = value;
      if (i < n)
	larger[n+j + (size_t)i*numAll] = rows != 0 ? (*rows)[i + (size_t)j*n] : value;
    }
  A.swap(larger);
}


// A = Q'*A*Q with the numNew columns of Q
static void
condense(std::vector<double> &A, int n, const std::vector<double> &Q, int numNew)
{
  std::vector<double> AQ((size_t)n*numNew), smaller((size_t)numNew*numNew);
  multiply(false, n, numNew, n, 1.0, &A[0], n, &Q[0], n, 0.0, &AQ[0], n);
  multiply(true, numNew, numNew, n, 1.0, &Q[0], n, &AQ[0], n, 0.0, &smaller[0], numNew);
  A.swap(smaller);
}


BlockEigenSolver::BlockEigenSolver()
:EigenSolver(EigenSOLVER_TAGS_BlockEigenSolver),
 theArpackSOE(0), theSOE(0), size(0), numMode(0),
 onlyArpack(false), noConvergence(false), diagonalMass(false), seed(1)
{

}


BlockEigenSolver::~BlockEigenSolver()
{

}


int
BlockEigenSolver::setEigenSOE(ArpackSOE &theArpSOE)
{
  theArpackSOE = &theArpSOE;
  return 0;
}


// called after each change of the model: the previous modes belong to other equations
int
BlockEigenSolver::setSize(void)
{
  size = theArpackSOE->Msize;
  numMode = 0;
  start.clear();
  onlyArpack = false;
  noConvergence = false;
  return 0;
}


int
BlockEigenSolver::solve(int numModes, bool generalized, bool findSmallest)
{
  if (generalized == false) {
    opserr << "BlockEigenSolver::solve() - only solves the generalized problem\n";
    return -1;
  }

  theSOE = theArpackSOE->theSOE;
  if (theSOE == 0) {
    opserr << "BlockEigenSolver::solve() - no LinearSOE set\n";
    return -1;
  }

  // the size of the ArpackSOE can be set before this solver is
  if (size != theArpackSOE->Msize)
    this->setSize();

  numMode = 0;

  int result;
  if (theArpackSOE->processID > 0)
    result = this->followOrders();
  else {
    if (onlyArpack == true || noConvergence == true || findSmallest == false)
      result = USE_ARPACK;
    else
      result = this->iterate(numModes);
    this->order(result, 0);
  }

  if (result == USE_ARPACK)
    return this->solveWithArpack(numModes, generalized, findSmallest);

  if (result != DONE) {
    start.clear();
    opserr << "BlockEigenSolver::solve() - the system of equations could not be solved\n";
    return -1;
  }

  return this->shareModes(numModes);
}


// The eigen analysis in process 0. Returns DONE, USE_ARPACK or FAILED.
//
// It looks for the largest eigenvalues 1/lambda of A = inverse(K)*M. The columns of V are a
// basis with V'*M*V = I, and W = A*V. Each vector of the basis has been solved for: with
// stiff parts in the model the solutions are not exact, and to derive K*V from the right-hand
// sides instead would turn the round-off into soft modes that do not exist.
//
// The tangent of large rotations is not quite symmetric. The symmetric part of V'*M*W is used,
// and the modes are exact enough if A*x has nothing more that is not in the basis.
int
BlockEigenSolver::iterate(int numModes)
{
  const int n = size;
  const int numKeep = numModes + NUM_SPARE;
  if (numModes >= n)
    return USE_ARPACK;

  const int maxBasis = std::max(60, 5*numModes);
  const int maxSolves = 100 + 20*numModes;

  // start vectors: the previous ones, completed with random ones
  int numStart = std::min(numKeep + 1, n);
  Columns Y(start);
  if (Y.size() > (size_t)(numStart - 1)*n)
    Y.resize((size_t)(numStart - 1)*n);
  Y.reserve((size_t)numStart*n);
  while (Y.size() < (size_t)numStart*n)
    Y.push_back(this->random());

  if (this->prepareMass() < 0)
    return FAILED;

  Columns V, W, MY, Z, MZ;
  this->multiplyMass(Y, MY);
  int numNew = this->orthonormalize(Y, MY, V);
  if (numNew < numModes)
    return USE_ARPACK;
  numStart = numNew;

  std::vector<double> T, S;  // V'*M*W and W'*M*W
  std::vector<double> rows, columns, values, Q, lengths(numKeep);
  int numBasis = 0;
  int numSolves = 0;

  while (true) {

    // add the new vectors to the basis
    Z = MY;
    numSolves += numNew;
    if (this->solveSystem(Z) < 0)
      return FAILED;
    this->multiplyMass(Z, MZ);

    if (numBasis > 0)
      this->project(W, MY, rows);
    V.insert(V.end(), Y.begin(), Y.end());
    W.insert(W.end(), Z.begin(), Z.end());
    this->project(V, MZ, columns);
    enlarge(T, numBasis, numNew, columns, &rows);
    this->project(W, MZ, columns);
    enlarge(S, numBasis, numNew, columns);
    numBasis += numNew;

    // the best approximations in the space of the basis: x = V*q, the last ones are the lowest modes
    if (symmetricEigen(T, numBasis, values, Q) < 0)
      return USE_ARPACK;

    // a softened structure: one of the eigenvalues next to zero is negative. NaN as well
    double last = values[numBasis - numModes];
    if (!(last > 0.0) || -values[0] >= last)
      return USE_ARPACK;

    // continue with the modes that are not exact enough: with the part of A*x outside of the basis
    std::vector<double> factorsV, factorsW, inside(numBasis);
    int numToDo = 0;
    for (int i=0; i<numBasis; i++) {
      int column = numBasis - 1 - i;
      const double *q = &Q[(size_t)column*numBasis];

      // the first time also with the highest one, which is mainly the new random vector
      bool improve = numBasis == numStart && numSolves == numStart && column == 0;
      if (i >= numKeep && improve == false)
	continue;

      double square = 0.0, squareInside = 0.0;  // of the length of A*x
      for (int k=0; k<numBasis; k++) {
	double sumS = 0.0;
	inside[k] = 0.0;
	for (int l=0; l<numBasis; l++) {
	  sumS += S[k + (size_t)l*numBasis]*q[l];
	  inside[k] += T[k + (size_t)l*numBasis]*q[l];
	}
	square += q[k]*sumS;
	squareInside += inside[k]*inside[k];
      }
      if (i < numKeep)
	lengths[i] = sqrt(square);
      if (i < numModes && !(square - squareInside <= TOLERANCE*TOLERANCE*square))
	improve = true;

      if (improve == true) {
	for (int k=0; k<numBasis; k++) {
	  factorsW.push_back(q[k]);
	  factorsV.push_back(-inside[k]);
	}
	numToDo++;
      }
    }

    if (numToDo == 0)
      break;

    if (numSolves + numToDo > maxSolves) {
      noConvergence = true;
      return USE_ARPACK;
    }

    this->combine(W, factorsW, numToDo, Y);
    this->combine(V, factorsV, numToDo, Z);
    for (size_t i=0; i<Y.size(); i++)
      Y[i] += Z[i];

    // no more space: only keep the best approximations
    if (numBasis + numToDo > maxBasis) {
      int numBest = std::min(numBasis, numModes + numKeep);
      std::vector<double> best(Q.end() - (size_t)numBest*numBasis, Q.end());
      this->combine(V, best, numBest, Z);
      V.swap(Z);
      this->combine(W, best, numBest, Z);
      W.swap(Z);

      condense(T, numBasis, best, numBest);
      condense(S, numBasis, best, numBest);
      numBasis = numBest;

      // the approximations are the basis now
      values.erase(values.begin(), values.end() - numBest);
      Q.assign((size_t)numBest*numBest, 0.0);
      for (int i=0; i<numBest; i++)
	Q[i + (size_t)i*numBest] = 1.0;
    }

    this->multiplyMass(Y, MY);
    numNew = this->orthonormalize(Y, MY, V);
    if (numNew == 0)  // the basis has everything
      break;
  }

  // A*x is a better approximation than x, and it is exact where there is no mass
  int numBest = std::min(numBasis, numKeep);
  std::vector<double> factors;
  for (int i=0; i<numBest; i++) {
    const double *q = &Q[(size_t)(numBasis-1-i)*numBasis];
    for (int k=0; k<numBasis; k++)
      factors.push_back(lengths[i] > 0.0 ? q[k]/lengths[i] : 0.0);
  }
  this->combine(W, factors, numBest, start);

  Columns modes(start.begin(), start.begin() + (size_t)numModes*n);
  if (this->makeOrthogonal(modes, eigenvectors) < 0)
    return USE_ARPACK;

  eigenvalues.resize(numModes);
  for (int i=0; i<numModes; i++)
    eigenvalues[i] = theArpackSOE->shift + 1.0/values[numBasis-1-i];

  return DONE;
}


// Remove from Y what is in the basis V already, then make the vectors orthonormal
// (Y'*M*Y = I). MY = M*Y. Vectors without anything new are dropped, the number of
// the others is returned.
int
BlockEigenSolver::orthonormalize(Columns &Y, Columns &MY, const Columns &V)
{
  const int n = size;
  int numY = (int)(Y.size()/n);
  const int numV = (int)(V.size()/n);

  for (int j=0; j<numY; j++) {
    double sum = 0.0;
    for (size_t i=(size_t)j*n; i<(size_t)(j+1)*n; i++)
      sum += Y[i]*MY[i];
    double fact = sum > 0.0 ? 1.0/sqrt(sum) : 0.0;
    for (size_t i=(size_t)j*n; i<(size_t)(j+1)*n; i++) {
      Y[i] *= fact;
      MY[i] *= fact;
    }
  }

  std::vector<double> C, G, g, U;
  Columns result;

  // the second time for the round-off of the first one
  for (int pass=0; pass<2; pass++) {

    if (numV > 0) {
      this->project(V, MY, C);
      multiply(false, n, numY, numV, -1.0, &V[0], n, &C[0], numV, 1.0, &Y[0], n);
    }
    if (numV > 0 || pass > 0)
      this->multiplyMass(Y, MY);

    this->project(Y, MY, G);
    if (symmetricEigen(G, numY, g, U) < 0)
      return 0;

    std::vector<double> factors;
    int numNew = 0;
    for (int j=0; j<numY; j++)
      if (g[j] > NOTHING_NEW) {
	for (int i=0; i<numY; i++)
	  factors.push_back(U[i + (size_t)j*numY]/sqrt(g[j]));
	numNew++;
      }
    if (numNew == 0)
      return 0;

    this->combine(Y, factors, numNew, result);
    Y.swap(result);
    this->combine(MY, factors, numNew, result);
    MY.swap(result);
    numY = numNew;
  }

  return numY;
}


// The closest vectors with result'*M*result = I. Modal damping relies on it, and A*x is only
// orthogonal up to the error of the modes and the unsymmetric part of the stiffness
int
BlockEigenSolver::makeOrthogonal(const Columns &X, Columns &result)
{
  Columns MX;
  std::vector<double> G, g, U;
  int numX = (int)(X.size()/size);

  this->multiplyMass(X, MX);
  this->project(X, MX, G);
  if (symmetricEigen(G, numX, g, U) < 0 || !(g[0] > 0.0))
    return -1;

  // X times the inverse square root of G
  std::vector<double> factors((size_t)numX*numX, 0.0);
  for (int k=0; k<numX; k++)
    for (int j=0; j<numX; j++)
      for (int i=0; i<numX; i++)
	factors[i + (size_t)j*numX] += U[i + (size_t)k*numX]*U[j + (size_t)k*numX]/sqrt(g[k]);

  this->combine(X, factors, numX, result);
  return 0;
}


// result = X*factors
void
BlockEigenSolver::combine(const Columns &X, const std::vector<double> &factors, int numNew,
			  Columns &result)
{
  int numX = (int)(X.size()/size);
  result.resize((size_t)numNew*size);
  multiply(false, size, numNew, numX, 1.0, &X[0], size, &factors[0], numX, 0.0, &result[0], size);
}


// result = X'*Y
void
BlockEigenSolver::project(const Columns &X, const Columns &Y, std::vector<double> &result)
{
  int numX = (int)(X.size()/size);
  int numY = (int)(Y.size()/size);
  result.assign((size_t)numX*numY, 0.0);
  multiply(true, numX, numY, size, 1.0, &X[0], size, &Y[0], size, 0.0, &result[0], numX);
}


// between -1 and 1, the same numbers in each run
double
BlockEigenSolver::random(void)
{
  seed = (unsigned int)((seed*48271ULL) % 2147483647ULL);
  return 2.0*seed/2147483647.0 - 1.0;
}


int
BlockEigenSolver::solveSystem(Columns &B)
{
  int numColumns = (int)(B.size()/size);
  this->order(SOLVE, numColumns);
  return theSOE->solveBlock(&B[0], numColumns);
}


int
BlockEigenSolver::prepareMass(void)
{
  this->order(MASS_CHECK, 0);
  return this->checkMass();
}


int
BlockEigenSolver::multiplyMass(const Columns &X, Columns &MX)
{
  int numColumns = (int)(X.size()/size);
  MX.resize(X.size());

  if (diagonalMass == true) {
    for (int j=0; j<numColumns; j++) {
      const double *x = &X[(size_t)j*size];
      double *result = &MX[(size_t)j*size];
      for (int i=0; i<size; i++)
	result[i] = mass[i]*x[i];
    }
    return 0;
  }

  this->order(MASS_PRODUCT, numColumns);

  int numChannels = theArpackSOE->processID == -1 ? 0 : theArpackSOE->numChannels;
  Vector all(const_cast<double *>(&X[0]), (int)X.size());
  for (int c=0; c<numChannels; c++)
    theArpackSOE->theChannels[c]->sendVector(0, 0, all);

  for (int j=0; j<numColumns; j++)
    this->localMassProduct(&X[(size_t)j*size], &MX[(size_t)j*size]);

  Vector sum(&MX[0], (int)MX.size());
  if (numChannels > 0) {
    Vector other((int)MX.size());
    for (int c=0; c<numChannels; c++) {
      theArpackSOE->theChannels[c]->recvVector(0, 0, other);
      sum += other;
    }
  }
  return 0;
}


void
BlockEigenSolver::order(int what, int numColumns)
{
  if (theArpackSOE->processID != 0)
    return;

  ID data(2);
  data(0) = what;
  data(1) = numColumns;
  for (int i=0; i<theArpackSOE->numChannels; i++)
    theArpackSOE->theChannels[i]->sendID(0, 0, data);
}


// what the other processes do while process 0 is in iterate(). Returns how it ended
int
BlockEigenSolver::followOrders(void)
{
  Channel *theChannel = theArpackSOE->theChannels[0];
  ID data(2);

  while (true) {
    if (theChannel->recvID(0, 0, data) < 0)
      return FAILED;

    if (data(0) == MASS_CHECK) {
      this->checkMass();

    } else if (data(0) == MASS_PRODUCT) {
      Vector all(data(1)*size), result(data(1)*size);
      theChannel->recvVector(0, 0, all);
      for (int j=0; j<data(1); j++)
	this->localMassProduct(&all(j*size), &result(j*size));
      theChannel->sendVector(0, 0, result);

    } else if (data(0) == SOLVE) {
      // an error is reported by process 0
      theSOE->solveBlock(0, data(1));

    } else
      return data(0);
  }
}


// Is the mass matrix diagonal in all processes? Then process 0 gets all of it
int
BlockEigenSolver::checkMass(void)
{
  int processID = theArpackSOE->processID;
  int numChannels = theArpackSOE->numChannels;
  Channel **theChannels = theArpackSOE->theChannels;
  Vector local(theArpackSOE->M, size);
  ID data(1);

  diagonalMass = theArpackSOE->mDiagonal;

  if (processID > 0) {
    data(0) = diagonalMass ? 1 : 0;
    theChannels[0]->sendID(0, 0, data);
    theChannels[0]->recvID(0, 0, data);
    diagonalMass = data(0) == 1;
    if (diagonalMass == true)
      theChannels[0]->sendVector(0, 0, local);
    return 0;
  }

  if (processID == 0) {
    for (int i=0; i<numChannels; i++) {
      theChannels[i]->recvID(0, 0, data);
      if (data(0) != 1)
	diagonalMass = false;
    }
    data(0) = diagonalMass ? 1 : 0;
    for (int i=0; i<numChannels; i++)
      theChannels[i]->sendID(0, 0, data);
  }

  if (diagonalMass == true) {
    mass.assign(theArpackSOE->M, theArpackSOE->M + size);
    if (processID == 0) {
      Vector sum(&mass[0], size), other(size);
      for (int i=0; i<numChannels; i++) {
	theChannels[i]->recvVector(0, 0, other);
	sum += other;
      }
    }
  }
  return 0;
}


// product with the mass of the elements and nodes of this process
void
BlockEigenSolver::localMassProduct(const double *x, double *result)
{
  if (theArpackSOE->mDiagonal == true) {
    const double *M = theArpackSOE->M;
    for (int i=0; i<size; i++)
      result[i] = M[i]*x[i];
    return;
  }

  Vector X(const_cast<double *>(x), size);
  Vector Y(result, size);
  Y.Zero();

  AnalysisModel *theModel = theArpackSOE->theModel;

  FE_Element *elePtr;
  FE_EleIter &theEles = theModel->getFEs();
  while ((elePtr = theEles()) != 0)
    Y.Assemble(elePtr->getM_Force(X, 1.0), elePtr->getID(), 1.0);

  DOF_Group *dofPtr;
  DOF_GrpIter &theDofs = theModel->getDOFs();
  while ((dofPtr = theDofs()) != 0)
    Y.Assemble(dofPtr->getM_Force(X, 1.0), dofPtr->getID(), 1.0);
}


// all processes get the eigenvalues and eigenvectors of process 0
int
BlockEigenSolver::shareModes(int numModes)
{
  int res = 0;
  eigenvalues.resize(numModes);
  eigenvectors.resize((size_t)numModes*size);

  if (theArpackSOE->processID != -1) {
    Vector values(&eigenvalues[0], numModes);
    Vector vectors(&eigenvectors[0], numModes*size);
    if (theArpackSOE->processID > 0) {
      res += theArpackSOE->theChannels[0]->recvVector(0, 0, values);
      res += theArpackSOE->theChannels[0]->recvVector(0, 0, vectors);
    } else
      for (int i=0; i<theArpackSOE->numChannels; i++) {
	res += theArpackSOE->theChannels[i]->sendVector(0, 0, values);
	res += theArpackSOE->theChannels[i]->sendVector(0, 0, vectors);
      }
  }

  if (res < 0) {
    opserr << "BlockEigenSolver::shareModes - failed to send or receive the modes\n";
    return -1;
  }

  numMode = numModes;
  return 0;
}


int
BlockEigenSolver::solveWithArpack(int numModes, bool generalized, bool findSmallest)
{
  start.clear();

  ArpackSolver theArpackSolver;
  theArpackSolver.setEigenSOE(*theArpackSOE);
  theArpackSolver.setSize();
  int result = theArpackSolver.solve(numModes, generalized, findSmallest);
  if (result != 0) {
    onlyArpack = false;
    return result < 0 ? result : -1;
  }

  eigenvalues.resize(numModes);
  eigenvectors.resize((size_t)numModes*size);
  bool positive = true;
  for (int i=0; i<numModes; i++) {
    eigenvalues[i] = theArpackSolver.getEigenvalue(i+1);
    if (!(eigenvalues[i] > theArpackSOE->shift))
      positive = false;
    Vector vector(&eigenvectors[(size_t)i*size], size);
    vector = theArpackSolver.getEigenvector(i+1);
  }

  onlyArpack = !positive;
  if (positive == true && findSmallest == true)
    start = eigenvectors;

  numMode = numModes;
  return 0;
}


const Vector &
BlockEigenSolver::getEigenvector(int mode)
{
  if (mode <= 0 || mode > numMode) {
    opserr << "BlockEigenSolver::getEigenvector() - mode is out of range (1 - " << numMode << ")\n";
    theVector.resize(size);
    theVector.Zero();
    return theVector;
  }

  theVector.setData(&eigenvectors[(size_t)(mode-1)*size], size);
  return theVector;
}


double
BlockEigenSolver::getEigenvalue(int mode)
{
  if (mode <= 0 || mode > numMode) {
    opserr << "BlockEigenSolver::getEigenvalue() - mode is out of range (1 - " << numMode << ")\n";
    return -1;
  }

  return eigenvalues[mode-1];
}


int
BlockEigenSolver::sendSelf(int commitTag, Channel &theChannel)
{
  return 0;
}


int
BlockEigenSolver::recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker)
{
  return 0;
}
