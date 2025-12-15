#include "MDParameters.h"
#include <cmath>
#include <stdexcept>

MDParameters MDParameters::defaultParameters() {
    MDParameters p;
    p.numberAtoms = 1000;
    p.xInitialization = InitialXVGenerator::xvFromAscii;
    p.vInitialization = InitialXVGenerator::generateInitialXV;
    p.boxSize[0] = 10.0;
    p.boxSize[1] = 10.0;
    p.boxSize[2] = 10.0;
    p.numberAtomsOnBoxEdge[0] = 10;
    p.numberAtomsOnBoxEdge[1] = 10;
    p.numberAtomsOnBoxEdge[2] = 10;
    p.randomSeed = 42;
    p.initialTemperature = 1.0;
    p.mdType = SimulationType::constantEnergy;
    p.targetTemperature = 1.0;
    p.temperatureCouplingTime = 1.0;
    p.numberMDSteps = 1000;
    p.initialTime = 0.0;
    p.timeStep = 0.005;
    p.atomicMass = 1.0;
    p.epsilonLJ = 1.0;
    p.sigmaLJ = 1.0;
    p.interactionCutoffRadius = 2.5;
    p.propertyPrintingInterval = 1;
    p.trajectoryOutputInterval = 5;
    p.trajectoryOutput = false;
    p.numberRadialDistrPoints = 100;
    p.radialDistrCutoffRadius = 2.5;
    p.applyPBC = true;
    p.printRDF = true;
    p.stopCOMTrans = 100;
    //===========================================
    //Additional Parameters used for Dimers
    p.simulateDimers = false;
    p.EPotType = BondPotentialType::Harmonic;
    p.SHAKE = false;
    p.Delta = 0.0;
    p.BondDistance = std::pow(2.0,1./6.) * p.sigmaLJ;
    //===========================================
    return p;
}

InitialXVGenerator initialXVGeneratorFromInt(int ntxi) {
    switch (ntxi) {
        case 0:
            return InitialXVGenerator::xvFromAscii;
        case 1:
            return InitialXVGenerator::generateInitialXV;
        default:
            throw std::runtime_error("Invalid value for XVInitialization\n");
    }
}

int initialXVGeneratorToInt(InitialXVGenerator ntxi) {
    switch (ntxi) {
        case InitialXVGenerator::generateInitialXV:
            return 0;
        case InitialXVGenerator::xvFromAscii:
            return 1;
        default:
            throw std::runtime_error("Invalid value for ntxi\n");
    }
}

SimulationType simulationTypeFromInt(int ntt) {
    switch (ntt) {
        case 0:
            return SimulationType::constantEnergy;
        case 1:
            return SimulationType::constantTemperature;
        default:
            throw std::runtime_error("Invalid value for MDType\n");
    }
}

int simulationTypeToInt(SimulationType ntt) {
    switch (ntt) {
        case SimulationType::constantEnergy:
            return 0;
        case SimulationType::constantTemperature:
            return 1;
        default:
            throw std::runtime_error("Invalid value for ntt\n");
    }
    
}
//================================================================
//Handling BondPotentialType conversions
BondPotentialType bondPotentialTypeFromInt(int num) {
    switch (num) {
    case 0:
      return BondPotentialType::Harmonic;
    case 1:
      return BondPotentialType::Morse;
    default:
      throw std::runtime_error("Invalid value for EPotType\n");
    }
}


int bondPotentialTypeToInt(BondPotentialType num) {
    switch (num) {
    case BondPotentialType::Harmonic:
      return 0;
    case BondPotentialType::Morse:
      return 1;
    default:
      throw std::runtime_error("Invalid value for num\n");
    }
}
//================================================================

