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

// Description: This file contains the class definition for BlockEigenSolver.
// It solves the generalized eigenvalue problem K*x = lambda*M*x of an ArpackSOE
// for the lowest modes, starting from the modes of the previous call, for
// analyses that need the modes at every step (modal damping).
//
// All modes are improved together (block Krylov method with Rayleigh-Ritz):
//   1. the start vectors are the previous modes, some spare vectors and a new
//      random one, to notice modes that were not among the lowest before;
//   2. solve K*Y = M*X for them and find the best approximation of the modes in
//      the space of all the vectors X used so far;
//   3. repeat it with the errors of the modes that are not exact enough.
// ARPACK starts from one vector. This has only one of the modes with the same
// eigenvalue in it, which are common in symmetric structures: a start from the
// sum of the previous modes can miss the others.
//
// The first call and the one after a change of the model start from random
// vectors. ArpackSolver is used if there is a negative eigenvalue, for the
// largest modes, and until the next change of the model if the method does not
// converge.
//
// If the model is split over several processes, process 0 does the vector
// operations and orders the others to take part in the products with M and in
// the solution of the system of equations.

#ifndef BlockEigenSolver_h
#define BlockEigenSolver_h

#include <EigenSolver.h>
#include <Vector.h>
#include <vector>

class ArpackSOE;
class LinearSOE;

class BlockEigenSolver : public EigenSolver
{
  public:
    BlockEigenSolver();
    ~BlockEigenSolver();

    int solve(int numModes, bool generalized, bool findSmallest = true);
    int setSize(void);
    int setEigenSOE(ArpackSOE &theSOE);

    const Vector &getEigenvector(int mode);
    double getEigenvalue(int mode);

    int sendSelf(int commitTag, Channel &theChannel);
    int recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker);

  private:
    typedef std::vector<double> Columns;  // vectors of all the equations, one after the other

    // process 0
    int iterate(int numModes);
    int prepareMass(void);
    int multiplyMass(const Columns &X, Columns &MX);
    int solveSystem(Columns &B);
    int orthonormalize(Columns &Y, Columns &MY, const Columns &V);
    int makeOrthogonal(const Columns &X, Columns &result);
    void combine(const Columns &X, const std::vector<double> &factors, int numNew, Columns &result);
    void project(const Columns &X, const Columns &Y, std::vector<double> &result);
    double random(void);

    // the other processes
    int followOrders(void);

    // all processes
    void order(int what, int numColumns);
    int checkMass(void);
    void localMassProduct(const double *x, double *result);
    int shareModes(int numModes);
    int solveWithArpack(int numModes, bool generalized, bool findSmallest);

    ArpackSOE *theArpackSOE;
    LinearSOE *theSOE;
    int size;               // number of equations
    int numMode;            // number of modes of the last solution
    std::vector<double> eigenvalues;
    Columns eigenvectors;
    Vector theVector;

    Columns start;          // modes and spare vectors for the next call, empty after a change of the model
    bool onlyArpack;        // negative eigenvalues in the last call
    bool noConvergence;     // since the last change of the model
    bool diagonalMass;      // in all the processes
    std::vector<double> mass;
    unsigned int seed;
};

#endif
