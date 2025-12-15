#ifndef MDPARAMETERS_H
#define MDPARAMETERS_H

#include <string>

enum class InitialXVGenerator {
    generateInitialXV,
    xvFromAscii,
};

enum class SimulationType {
    constantEnergy,
    constantTemperature
};
//==================================
//Additional Class for the different Potential Types
enum class BondPotentialType {
  Harmonic,
  Morse

};
//==================================
/*!
 * This struct contains the parameters for a MD simulation for the Lennard-Jones model.
 */
struct MDParameters {
    static MDParameters defaultParameters();

    std::string title;
    int numberAtoms;
    double atomicMass;
    SimulationType mdType;
    double boxSize[3];
    int numberMDSteps;
    double initialTime;
    double timeStep;
    double initialTemperature;
    double targetTemperature;
    double temperatureCouplingTime;
    int randomSeed;
    InitialXVGenerator xInitialization;
    InitialXVGenerator vInitialization;
    int numberAtomsOnBoxEdge[3];
    double epsilonLJ;
    double sigmaLJ;
    double interactionCutoffRadius;
    int propertyPrintingInterval;
    int numberRadialDistrPoints;
    double radialDistrCutoffRadius;
    bool trajectoryOutput;
    int trajectoryOutputInterval;
    bool applyPBC;
    bool printRDF;
    int stopCOMTrans;
  //================================
    bool simulateDimers;
    BondPotentialType EPotType;
    bool SHAKE;
  int MaxIterations;
  double Delta;
  double BondDistance;
  
  //=================================
};

InitialXVGenerator initialXVGeneratorFromInt(int ntxi);

int initialXVGeneratorToInt(InitialXVGenerator ntxi);

SimulationType simulationTypeFromInt(int ntt);

int simulationTypeToInt(SimulationType ntt);

BondPotentialType bondPotentialTypeFromInt(int num);

int bondPotentialTypeToInt(BondPotentialType num);


#endif // MDPARAMETERS_H
