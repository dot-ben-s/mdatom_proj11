#include "ParameterValidityChecker.h"

ParameterValidityChecker::ParameterValidityChecker(const MDParameters &parameters)
        : par(parameters) {
    parametersValid = checkValidity();
}

bool ParameterValidityChecker::valid() const {
    return parametersValid;
}

std::string ParameterValidityChecker::getErrorMessage() const {
    return errorMessage;
}

bool ParameterValidityChecker::checkValidity() {
    if ( par.applyPBC != 0 && ( par.boxSize[0] == 0.0 || par.boxSize[1] == 0.0 || par.boxSize[2] == 0.0 ) ) {
        errorMessage = "BoxSize(x/y/z) == 0.0";
        return false;
    }
    if (par.xInitialization == InitialXVGenerator::generateInitialXV &&
        (par.numberAtomsOnBoxEdge[0] == 0 || par.numberAtomsOnBoxEdge[1] == 0 || par.numberAtomsOnBoxEdge[2] == 0)) {
        errorMessage = "XInitialization == 0 and NAtomsOnBoxEdge(x/y/z) == 0";
        return false;
    }
    if (par.mdType == SimulationType::constantTemperature && par.temperatureCouplingTime <= 0) {
        errorMessage = "MDType == 1 and TemperatureCouplingTime <= 0";
        return false;
    }
    if (par.atomicMass <= 0) {
        errorMessage = "AtomicMass <= 0";
        return false;
    }
    if ( par.applyPBC != 0 && ( 2 * par.interactionCutoffRadius > par.boxSize[0] || 2 * par.interactionCutoffRadius > par.boxSize[1] ||
        2 * par.interactionCutoffRadius > par.boxSize[2] ) ) {
        errorMessage = "2*InteractionCutoffRadius > BoxSize(x/y/z)";
        return false;
    }
    if (par.propertyPrintingInterval == 0 ) {
        errorMessage = "PropertyPrintingInterval == 0";
        return false;
    }
    if ( par.trajectoryOutput != 0 && par.trajectoryOutputInterval == 0) {
        errorMessage = "TrajectoryOutputInterval == 0";
        return false;
    }
    if ( par.printRDF && par.numberRadialDistrPoints < 1) {
        errorMessage = "NumberRadialDistrPoints < 1";
        return false;
    }
    if ( par.applyPBC != 0 && ( 2 * par.radialDistrCutoffRadius > par.boxSize[0] || 2 * par.radialDistrCutoffRadius > par.boxSize[1] ||
        2 * par.radialDistrCutoffRadius > par.boxSize[2] ) ) {
        errorMessage = "2*RadialDistrCutoffRadius > BoxSize(x/y/z)";
        return false;
    }
    //================================================================
    //Simulating Dimers with an odd number of Atoms is hardly meaningful!
    if( par.simulateDimers != 0 && (par.numberAtoms)%2){
      errorMessage = "Odd number of Atoms when simulating Dimers";
      return false;
    }
    if(par.simulateDimers && par.SHAKE){
      errorMessage = "Either use Potential Energy or SHAKE but not both";
      return false;
    }
    if(par.SHAKE && (par.Delta <= 0 || par.MaxIterations <= 0 || par.BondDistance <= 0)){
	errorMessage = "SHAKE input parameters make no sense";
	  return false;
	
      }
      //================================================================
    return true;
}
