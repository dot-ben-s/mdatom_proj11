#include "InteractionCalculator.h"
#include <cmath>
#include <stdexcept>
#include <iostream>

inline int nearestInteger(double x) {
    return x > 0 ? static_cast<int>(x + 0.5) : static_cast<int>(x - 0.5);
}

InteractionCalculator::InteractionCalculator(const MDParameters &parameters)
        : par(parameters),
          radialDistribution(parameters.numberRadialDistrPoints, parameters.radialDistrCutoffRadius) {
    initializeValues();
}

void InteractionCalculator::initializeValues() {
    sig6 = par.sigmaLJ * par.sigmaLJ;
    sig6 = sig6 * sig6 * sig6;
    c6 = 4. * par.epsilonLJ * sig6;
    c12 = c6 * sig6;
    rcutf2 = par.interactionCutoffRadius * par.interactionCutoffRadius;
    for (int m = 0; m < 3; m++)
        inverseBoxLength[m] = 1.0 / par.boxSize[m];



    // inti own private Members ----------------------------------------------------------
    r0_ = std::pow(2.0, 1.0/6.0) * par.sigmaLJ;
    a_ = 0.6 / r0_;
    D_ = 100.0 * par.epsilonLJ;
    k_ = 72.0 * par.epsilonLJ / (r0_ * r0_);
    // -----------------------------------------------------------------------------------
}

void InteractionCalculator::calculate(const std::vector<double> &positions, std::vector<double> &forces) {
    resetVariablesToZero(forces);

    // Simulation with Dimers ------------------------------------------------------------
    if (par.simulateDimers){
        bool increment = 0;

        switch (par.EPotType){
            case BondPotentialType::Harmonic:
                // make bond between two Monomers with harmonic approximation
                for (int i = 0; i < par.numberAtoms - 1; i++) {
                    increment = 0;
                    if (i%2 == 0){
                        increment = 1;
                        calculateInteractionHarmonic(i, i+1, positions, forces);
                    }
                    for (int j = i + 1 + increment; j < par.numberAtoms; j++) {
                        calculateInteractionLJ(i, j, positions, forces);
                    }
                }

                virial /= 2.; //should work this way (not 100% sure)
                break;

            case BondPotentialType::Morse:
                // make bond between two Monomers with Morse approximation
                for (int i = 0; i < par.numberAtoms - 1; i++) {
                    increment = 0;
                    if (i%2 == 0){
                        increment = 1;
                        calculateInteractionMorse(i, i+1, positions, forces);
                    }
                    for (int j = i + 1 + increment; j < par.numberAtoms; j++) {
                        calculateInteractionLJ(i, j, positions, forces);
                    }
                }

                virial /= 2.; //should work this way (not 100% sure)
                break;

            default:
                //default should not be reached
                throw std::runtime_error("Input variable error: Wrong specification for EPotType");
                break;
        }
    }

    // case SHAKE
    if (par.SHAKE){
        for (int i = 0; i < par.numberAtoms - 1; i++) {
	  if(i%2 == 1) calculateInteractionLJ(i, i+1, positions, forces);
	  //Skip bonded Interaction
          for (int j = i + 2; j < par.numberAtoms; j++) {
	    calculateInteractionLJ(i, j, positions, forces);
          }
        }
        virial /= 2.;
    }

    // -----------------------------------------------------------------------------------

    // normal case, no simulation for Dimers
    if (par.SHAKE == 0 && par.simulateDimers == 0){
        for (int i = 0; i < par.numberAtoms - 1; i++) {
            for (int j = i + 1; j < par.numberAtoms; j++) {
                calculateInteractionLJ(i, j, positions, forces);
            }
        }
        virial /= 2.;
    }
}

void InteractionCalculator::resetVariablesToZero(std::vector<double> &forces) {
    radialDistribution.setZero();
    potentialEnergy = 0;
    virial = 0;
    int nat3 = 3 * par.numberAtoms;
    for (int j3 = 0; j3 < nat3; j3++)
        forces[j3] = 0;
}

void InteractionCalculator::calculateInteractionLJ(int i, int j, const std::vector<double> &positions,
                                                 std::vector<double> &forces) {
    computeDistanceVector(i, j, positions);
    calculateSquaredDistance();
    if (rij2 < rcutf2) {
        calculatePotentialAndForceMagnitude();
        potentialEnergy += eij;
        calculateForceAndVirialContributions(i, j, forces);
    }
    radialDistribution.addPairAtSquaredDistance(rij2);
}




// own Member functions --------------------------------------------------------------

void InteractionCalculator::calculateInteractionHarmonic(int i, int j, const std::vector<double> &positions, std::vector<double> &forces){

    computeDistanceVector(i, j, positions);
    calculateSquaredDistance();

    if (rij2 < rcutf2) {
        //calculate eij, dij for harmonic Potential
        eij = std::pow(std::sqrt(rij2) - r0_, 2) * k_ * 0.5;
        dij = -(std::sqrt(rij2) - r0_) * k_ / std::sqrt(rij2);

        potentialEnergy += eij;
        //calculateForceAndVirialContributions(i, j, forces);
        //inline function without virial contribution
        int i3 = 3 * i;
        int j3 = 3 * j;
        for (int m = 0; m < 3; m++) {
            double df = xij[m] * dij;
            forces[i3 + m] += df;
            forces[j3 + m] -= df;
        }
    }
    radialDistribution.addPairAtSquaredDistance(rij2);
}

void InteractionCalculator::calculateInteractionMorse(int i, int j, const std::vector<double> &positions, std::vector<double> &forces){

    computeDistanceVector(i, j, positions);
    calculateSquaredDistance();

    if (rij2 < rcutf2) {
        //calculate eij, dij for morse Potential
        double temp_exp = std::exp(a_ * (r0_ - std::sqrt(rij2)));
        eij = D_ * std::pow((1.0 - temp_exp), 2);
        dij = -2 * D_ * a_ * temp_exp * (1.0 - temp_exp) / std::sqrt(rij2);

        potentialEnergy += eij;

        //calculateForceAndVirialContributions(i, j, forces);
        //inline function without virial contribution
        int i3 = 3 * i;
        int j3 = 3 * j;
        for (int m = 0; m < 3; m++) {
            double df = xij[m] * dij;
            forces[i3 + m] += df;
            forces[j3 + m] -= df;
        }
    }
    radialDistribution.addPairAtSquaredDistance(rij2);
}
// -----------------------------------------------------------------------------------




void InteractionCalculator::computeDistanceVector(int i, int j, const std::vector<double> &positions) {
    int i3 = 3 * i;
    int j3 = 3 * j;
    if (par.applyPBC) {
        for (int m = 0; m < 3; ++m) {
            xij[m] = positions[i3 + m] - positions[j3 + m];
            xij[m] = xij[m] - nearestInteger(xij[m] * inverseBoxLength[m]) * par.boxSize[m];
        }
    } else {
        for (int m = 0; m < 3; ++m) {
            xij[m] = positions[i3 + m] - positions[j3 + m];
        }
    }
}

void InteractionCalculator::calculateSquaredDistance() {
    rij2 = 0;
    for (int m = 0; m < 3; m++)
        rij2 += xij[m] * xij[m];
}

void InteractionCalculator::calculatePotentialAndForceMagnitude() {
    double riji2 = 1.0 / rij2; // inverse inter-particle distance squared
    double riji6 = riji2 * riji2 * riji2; // inverse inter-particle distance (6th power)
    double crh = c12 * riji6;
    double crhh = crh - c6; //  L-J potential work variable
    eij = crhh * riji6;
    dij = 6. * (crh + crhh) * riji6 * riji2;
}

void InteractionCalculator::calculateForceAndVirialContributions(int i, int j, std::vector<double> &forces) {
    int i3 = 3 * i;
    int j3 = 3 * j;


    for (int m = 0; m < 3; m++) {

        // Force increment in direction of inter-particle vector
        //(note: xij[m]/rij is unit vector in inter-particle direction.)
        double df = xij[m] * dij;
        forces[i3 + m] += df;
        forces[j3 + m] -= df;


        // no additional if-statement needed for leaving out in case of SHAKE or Dimersim
	virial -= xij[m] * df;
	
    }
}

double InteractionCalculator::getPotentialEnergy() const {
    return potentialEnergy;
}

double InteractionCalculator::getVirial() const {
    return virial;
}

const InstantaneousRadialDistribution &InteractionCalculator::getInstantaneousRadialDistribution() const {
    return radialDistribution;
}
