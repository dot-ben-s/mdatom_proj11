#include "ParameterIO.h"
#include "MDParameters.h"
#include <fstream>
#include <iomanip>
#include <stdexcept>

using namespace std;

MDParameters ParameterIO::readParameters(const std::string &fileName) {
    ifstream fin;
    fin.open(fileName, std::ios::in);
    if (fin.bad())
        throw std::runtime_error("can't open " + fileName + "\n");

    MDParameters par;
    int iXInitialization, iVInitialization, iMdType, iTrajectoryOutput, iPrintRDF;

    
    //============================
    //int for Potential energy type
    int iBondPotentialEnergyType;
    //============================
    std::string dummy;

    getline(fin, dummy);
    getline(fin, par.title);

    getline(fin, dummy);
    fin >> par.numberAtoms
        >> par.atomicMass
        >> iMdType;

    fin.ignore(1024, '\n');
    getline(fin, dummy);
    fin >> par.randomSeed;
    fin >> par.applyPBC;

    fin.ignore(1024, '\n');
    getline(fin, dummy);
    fin >> par.boxSize[0]
        >> par.boxSize[1]
        >> par.boxSize[2];

    fin.ignore(1024, '\n');
    getline(fin, dummy);
    fin >> par.numberMDSteps
        >> par.initialTime
        >> par.timeStep;

    fin.ignore(1024, '\n');
    getline(fin, dummy);
    fin >> par.initialTemperature
        >> par.targetTemperature
        >> par.temperatureCouplingTime;

    fin.ignore(1024, '\n');
    getline(fin, dummy);
    fin >> iXInitialization
        >> iVInitialization
        >> par.stopCOMTrans;

    fin.ignore(1024, '\n');
    getline(fin, dummy);
    fin >> par.numberAtomsOnBoxEdge[0]
        >> par.numberAtomsOnBoxEdge[1]
        >> par.numberAtomsOnBoxEdge[2];

    fin.ignore(1024, '\n');
    getline(fin, dummy);
    fin >> par.epsilonLJ
        >> par.sigmaLJ
        >> par.interactionCutoffRadius;

    fin.ignore(1024, '\n');
    getline(fin, dummy);
    fin >> iPrintRDF
        >> par.numberRadialDistrPoints
        >> par.radialDistrCutoffRadius;

    fin.ignore(1024, '\n');
    getline(fin, dummy);
    fin >> iTrajectoryOutput
        >> par.trajectoryOutputInterval
        >> par.propertyPrintingInterval;
    
    //=======================================================
    //Read six new parameters from parameter file
    fin.ignore(1024,'\n');
    getline(fin,dummy);
    fin >> par.simulateDimers
	>> iBondPotentialEnergyType
	>> par.SHAKE;

    fin.ignore(1024,'\n');
    getline(fin,dummy);
    fin >> par.MaxIterations
	>> par.Delta
	>> par.BondDistance;
    //=======================================================

    par.xInitialization = initialXVGeneratorFromInt(iXInitialization);
    par.vInitialization = initialXVGeneratorFromInt(iVInitialization);
    
    //=======================================================================
    //int to enum type
    par.EPotType = bondPotentialTypeFromInt(iBondPotentialEnergyType);
    //======================================================================
    
    par.trajectoryOutput = iTrajectoryOutput > 0;
    par.printRDF = iPrintRDF > 0;
    par.mdType = simulationTypeFromInt(iMdType);

    return par;
}

void ParameterIO::saveParameters(const std::string &fileName, const MDParameters &par) {
    ofstream fout;
    fout.open(fileName, std::ios::out);
    if (fout.bad())
        throw std::runtime_error("can't open " + fileName + "\n");
    outputParameters(fout, par);
}

void ParameterIO::outputParameters(std::ostream &out, const MDParameters &par) {
    const int fieldWidth = 27;
    std::string separation = "";
    std::string labelLinePrefix = "# ";

    out << labelLinePrefix
        << "Title" << endl
        << par.title << endl;

    out << separation << labelLinePrefix
        << setw(fieldWidth) << "NumberAtoms"
        << setw(fieldWidth) << "AtomicMass"
        << setw(fieldWidth) << "ApplyThermostat"
        << endl << "  "
        << setw(fieldWidth) << par.numberAtoms
        << setw(fieldWidth) << par.atomicMass
        << setw(fieldWidth) << simulationTypeToInt(par.mdType)
        << endl;

        out << separation << labelLinePrefix
        << setw(fieldWidth) << "RandomSeed"
        << setw(fieldWidth) << "ApplyPBC"
        << endl << "  "
        << setw(fieldWidth) << par.randomSeed
        << setw(fieldWidth) << par.applyPBC
        << endl;

    out << separation << labelLinePrefix
        << setw(fieldWidth) << "BoxSize(x)"
        << setw(fieldWidth) << "BoxSize(y)"
        << setw(fieldWidth) << "BoxSize(z)"
        << endl << "  "
        << setw(fieldWidth) << par.boxSize[0]
        << setw(fieldWidth) << par.boxSize[1]
        << setw(fieldWidth) << par.boxSize[2]
        << endl;

    out << separation << labelLinePrefix
        << setw(fieldWidth) << "NumberMDSteps"
        << setw(fieldWidth) << "InitialTime"
        << setw(fieldWidth) << "TimeStep"
        << endl << "  "
        << setw(fieldWidth) << par.numberMDSteps
        << setw(fieldWidth) << par.initialTime
        << setw(fieldWidth) << par.timeStep
        << endl;

    out << separation << labelLinePrefix
        << setw(fieldWidth) << "InitialTemperature"
        << setw(fieldWidth) << "TargetTemperature"
        << setw(fieldWidth) << "TemperatureCouplingTime"
        << endl << "  "
        << setw(fieldWidth) << par.initialTemperature
        << setw(fieldWidth) << par.targetTemperature
        << setw(fieldWidth) << par.temperatureCouplingTime
        << endl;

    out << separation << labelLinePrefix
        << setw(fieldWidth) << "XInitialization"
        << setw(fieldWidth) << "VInitialization"
        << setw(fieldWidth) << "StopCOMTrans"
        << endl << "  "
        << setw(fieldWidth) << initialXVGeneratorToInt(par.xInitialization)
        << setw(fieldWidth) << initialXVGeneratorToInt(par.vInitialization)
        << setw(fieldWidth) << par.stopCOMTrans
        << endl;

    out << separation << labelLinePrefix
        << setw(fieldWidth) << "NAtomsOnBoxEdge(x)"
        << setw(fieldWidth) << "NAtomsOnBoxEdge(y)"
        << setw(fieldWidth) << "NAtomsOnBoxEdge(z)"
        << endl << "  "
        << setw(fieldWidth) << par.numberAtomsOnBoxEdge[0]
        << setw(fieldWidth) << par.numberAtomsOnBoxEdge[1]
        << setw(fieldWidth) << par.numberAtomsOnBoxEdge[2]
        << endl;

    out << separation << labelLinePrefix
        << setw(fieldWidth) << "EpsilonLJ"
        << setw(fieldWidth) << "SigmaLJ"
        << setw(fieldWidth) << "InteractionCutoffRadius"
        << endl << "  "
        << setw(fieldWidth) << par.epsilonLJ
        << setw(fieldWidth) << par.sigmaLJ
        << setw(fieldWidth) << par.interactionCutoffRadius
        << endl;

    out << separation << labelLinePrefix
        << setw(fieldWidth) << "PrintRDF"
        << setw(fieldWidth) << "NumberRadialDistrPoints"
        << setw(fieldWidth) << "RadialDistrCutoffRadius"
        << endl << "  "
        << setw(fieldWidth) << par.printRDF
        << setw(fieldWidth) << par.numberRadialDistrPoints
        << setw(fieldWidth) << par.radialDistrCutoffRadius
        << endl;

    out << separation << labelLinePrefix
        << setw(fieldWidth) << "TrajectoryOutput"
        << setw(fieldWidth) << "TrajectoryOutputInterval"
        << setw(fieldWidth) << "PropertyPrintingInterval"
        << endl << "  "
        << setw(fieldWidth) << par.trajectoryOutput
        << setw(fieldWidth) << par.trajectoryOutputInterval
        << setw(fieldWidth) << par.propertyPrintingInterval
        << endl;
    //========================================================
    //Printing out six additional Parameters
    out << separation << labelLinePrefix
	<< setw(fieldWidth) << "SimulateDimers"
	<< setw(fieldWidth) << "BondPotentialEnergyType"
	<< setw(fieldWidth) << "SHAKE"
	<< endl << "  "
	<< setw(fieldWidth) << par.simulateDimers
	<< setw(fieldWidth) << bondPotentialTypeToInt(par.EPotType)
	<< setw(fieldWidth) << par.SHAKE
	<< endl;

    out << separation << labelLinePrefix
	<< setw(fieldWidth) << "MaxIterations"
	<< setw(fieldWidth) << "Delta"
	<< setw(fieldWidth) << "BondDistance"
	<< endl << "  "
	<< setw(fieldWidth) << par.MaxIterations
	<< setw(fieldWidth) << par.Delta
	<< setw(fieldWidth) << par.BondDistance
	<< endl;
    //=========================================================

}
