#include "MDRun.h"
#include "PeriodicBoundaryConditions.h"
#include "CenterOfMassCalculator.h"
#include "TrajectoryFileWriter.h"
#include <cmath>
//#include <iostream> // DEBUGGING

MDRun::MDRun(const MDParameters &parameters, MDRunOutput &out, TrajectoryFileWriter &trajectoryFileWriter)
        : par(parameters),
          output(out),
          trajectoryWriter(trajectoryFileWriter),
          forceCalculator(parameters),
          radialDistribution(parameters.numberRadialDistrPoints, parameters.radialDistrCutoffRadius) {
}

void MDRun::run(std::vector<double> &x, std::vector<double> &v) {
    forces.resize(x.size());
    synchronizedPositions.resize(x.size());
    radialDistribution.setZero();

    initializeVariables();
    initializeTemperature(v);

    output.printInitialTemperature(properties[2] / fac);
    output.printIterationStart();
    if (par.trajectoryOutput) {
        trajectoryWriter.writeBeforeRun();
    }
    /* dynamics step */
    double time = par.initialTime;
    for (int nstep = 0; nstep < par.numberMDSteps; nstep++) {
      //==============================================================================
      // if SHAKE: call SHAKE function
      if (par.SHAKE){
          performStepSHAKE(x, v, nstep, time);
      }
      // normal case
      else performStep(x, v, nstep, time);	
      //===============================================================================
        time += par.timeStep;
    }

    printAverages(time);
}

void MDRun::initializeVariables() {
    nat3 = 3 * par.numberAtoms;
    const double boltzmannConstant = 8.3144598e-3; // units: K^-1 ps^-2 u nm^2
    fac = nat3 * boltzmannConstant / 2.;
    ekin0 = fac * par.targetTemperature;
    halfTimeStep = par.timeStep / 2;
    dtm = par.timeStep / par.atomicMass;
    vol = par.boxSize[0] * par.boxSize[1] * par.boxSize[2];

    propertyHeaderInterval = 100 * par.propertyPrintingInterval;
    comPrintingInterval = par.numberMDSteps / 10;
    if (comPrintingInterval < 10) {
        comPrintingInterval = 10;
    }
    if (comPrintingInterval < par.propertyPrintingInterval) {
        comPrintingInterval = par.propertyPrintingInterval;
    }
    if (propertyHeaderInterval > comPrintingInterval) {
        propertyHeaderInterval = comPrintingInterval;
    }
    for (int i = 0; i < numberProperties; i++) {
        properties[i] = 0.;
        averages[i] = 0.;
        fluctuations[i] = 0.;
    }

    //================================================================================
    //init own private Members
    if(par.SHAKE){
      delta = par.Delta;
      M = par.MaxIterations;
      dist = par.BondDistance;
    }
    //================================================================================

}

void MDRun::initializeTemperature(const std::vector<double> &velocities) {
    double kineticEnergy = 0;
    for (int j3 = 0; j3 < nat3; j3++) {
        kineticEnergy += velocities[j3] * velocities[j3];
    }
    kineticEnergy *= (par.atomicMass / 2.);
    properties[2] = kineticEnergy;
    if (par.mdType == SimulationType::constantTemperature) {
        // If the velocities are all zeros, the velocity rescaling might go crazy...
        // In that case, set ekg to the minimum value instead
        if (kineticEnergy < 1.e-6) {
            ekg = 1.0e-6;
        } else {
            ekg = kineticEnergy;
        }
    }
}

void MDRun::performStep(std::vector<double> &positions, std::vector<double> &velocities, int nstep, double time) {
    /* put atoms in central periodic box */
    if (par.applyPBC) {
        PeriodicBoundaryConditions::recenterAtoms(par.numberAtoms, positions, par.boxSize);
    }

    /* calculate forces, potential energy, virial
     * and contribution to the radial distribution function
     */
    forceCalculator.calculate(positions, forces);
    radialDistribution.addInstantaneousDistribution(forceCalculator.getInstantaneousRadialDistribution());
    double vir = forceCalculator.getVirial();
    properties[1] = forceCalculator.getPotentialEnergy();
    properties[3] = vir;

    /* determine velocity scaling factor, when coupling to a bath */
    double scal = 1;
    if (par.mdType == SimulationType::constantTemperature) {
        double dtt = par.timeStep / par.temperatureCouplingTime;
        scal = std::sqrt(1 + dtt * (ekin0 / ekg - 1));
    }

    /* perform leap-frog integration step,
     * calculate kinetic energy at time t+dt/2 ("next step") and at time t ("half step"),
     * and calculate pressure
     */
    //Kinetic Energy for the system;
    double prevStepKineticEnergy = 0.;
    double nextStepKineticEnergy = 0.;
    double halfStepKineticEnergy = 0.;

    //================================================================================
    //Changed Calculation of Pressure in case of Dimer Simulation
    //Kinetic Energy for the dimers
    double prevStepTranslEnergy = 0.;
    double nextStepTranslEnergy = 0.;
    double halfStepTranslEnergy = 0.;
    
    double oldVelocityAr[6];
    for (int j3 = 0; j3 < nat3; j3++) {
      
      double oldVelocity = velocities[j3];
      oldVelocityAr[j3%6] = oldVelocity;
      double newVelocity = (oldVelocity + forces[j3] * dtm) * scal;
      velocities[j3] = newVelocity;
      positions[j3] += newVelocity * par.timeStep;
	
      if(par.simulateDimers){
        if(j3%6==5){
          for(unsigned int i=0; i < 3; ++i ){
            double oldavg = (oldVelocityAr[i] + oldVelocityAr[i+3])/2.;
            double newavg = (velocities[j3 -5 + i] + velocities[j3 - 2 + i])/2.;
            prevStepTranslEnergy += oldavg * oldavg;
            nextStepTranslEnergy += newavg * newavg;
          }
        }
      }
	prevStepKineticEnergy += oldVelocity * oldVelocity;
	nextStepKineticEnergy += newVelocity * newVelocity;

    }
    prevStepKineticEnergy *= (par.atomicMass / 2.);
    nextStepKineticEnergy *= (par.atomicMass / 2.);

    prevStepTranslEnergy *= (par.atomicMass);
    nextStepTranslEnergy *= (par.atomicMass);
      

    // halfStepKineticEnergy *= (par.atomicMass / 8.);
    // Overwrite by Phil - cf Cuendet & van Gunsteren 2007, more accurate to average kin erg than vel!!!
    halfStepKineticEnergy = 0.5 * ( prevStepKineticEnergy + nextStepKineticEnergy );
    halfStepTranslEnergy = 0.5 * (prevStepTranslEnergy + nextStepTranslEnergy);
    //
    properties[2] = halfStepKineticEnergy;
    properties[0] = properties[1] + properties[2];
    double pres;
    if(par.simulateDimers) {
      pres = 2. * (halfStepTranslEnergy - vir) / (vol * 3.);
    }
    else{
      pres = 2. *(halfStepKineticEnergy - vir) / (vol * 3.);
    }
    //================================================================================
    
    properties[4] = pres;
    properties[6] = scal;
    properties[5] = halfStepKineticEnergy/fac;
    if (par.mdType == SimulationType::constantTemperature) {
        ekg = nextStepKineticEnergy;
    }

    /* update arrays for averages and fluctuations */
    for (int m = 0; m < numberProperties; m++) {
        averages[m] += properties[m];
        fluctuations[m] += properties[m] * properties[m];
    }

    printOutputForStep(positions, velocities, nstep, time);
    if (par.stopCOMTrans > 0 && (nstep + 1) % par.stopCOMTrans == 0) {
        CenterOfMassCalculator cm;
        cm.removeCenterOfMassTranslation(par.numberAtoms, velocities, par.atomicMass);
    }
}


//=======================================================================================
//Timestepping Function for SHAKE

// inline function (copied from PeriodicBoundaryConditions.cc)
inline int nearestInteger(double x) {
    return x > 0 ? static_cast<int>(x + 0.5) : static_cast<int>(x - 0.5);
}

//Perform Step with SHAKE
void MDRun::performStepSHAKE(std::vector<double> &positions, std::vector<double> &velocities, int nstep, double time) {
    /* put atoms in central periodic box */
    if (par.applyPBC) {
        PeriodicBoundaryConditions::recenterAtoms(par.numberAtoms, positions, par.boxSize);
    }

    /* calculate forces, potential energy, virial
     * and contribution to the radial distribution function
     */
    forceCalculator.calculate(positions, forces);
    radialDistribution.addInstantaneousDistribution(forceCalculator.getInstantaneousRadialDistribution());
    double vir = forceCalculator.getVirial();
    properties[1] = forceCalculator.getPotentialEnergy();
    properties[3] = vir;

    /* determine velocity scaling factor, when coupling to a bath */
    double scal = 1;
    if (par.mdType == SimulationType::constantTemperature) {
        double dtt = par.timeStep / par.temperatureCouplingTime;
        scal = std::sqrt(1 + dtt * (ekin0 / ekg - 1));
    }
    
    // kinetic Energy for Atoms
    double prevStepKineticEnergy = 0.;
    double nextStepKineticEnergy = 0.;
    double halfStepKineticEnergy = 0.;
    //kinetic Energy for Molecules (without rot Energy)
    double prevStepTranslEnergy = 0.;
    double nextStepTranslEnergy = 0.;
    double halfStepTranslEnergy = 0.;


// ---------------------------------------------------- function effectively changed from here

    //init arrays for one SHAKE step between two atoms
    double uncond_pos[6];
    double oldVelocityAr[6];

    double inverseBoxLength[3];
    for (int m = 0; m < 3; m++) {
        inverseBoxLength[m] = 1.0 / par.boxSize[m];
    }

    // iterate over all atoms
    for (int j3 = 0; j3 < nat3; j3++){

        // Perform unconstrained Leapfrog Step
        double oldVelocity = velocities[j3];
        oldVelocityAr[j3%6] = oldVelocity;
        double newVelocity = (oldVelocity + forces[j3] * dtm) * scal;
        uncond_pos[j3%6] = positions[j3] + newVelocity * par.timeStep;
        prevStepKineticEnergy += oldVelocity * oldVelocity;


        // perform SHAKE Algorithm
        if (j3%6 == 5){ //
            double dif_uncond[3]; // unconditional r_k1 - r_k2
            double r_init[3]; // at time t: r_k1 - r_k2

            // apply PeriodicBoundaryConditions
             int i = j3 - 5;
             int j = j3 - 2;
             if (par.applyPBC) {
                 for (int m = 0; m < 3; ++m) {
                     r_init[m] = positions[i + m] - positions[j + m];
                     r_init[m] = r_init[m] - nearestInteger(r_init[m] * inverseBoxLength[m]) * par.boxSize[m];

                     dif_uncond[m] = uncond_pos[i%6 + m] - uncond_pos[j%6 + m];
                     dif_uncond[m] = dif_uncond[m] - nearestInteger(dif_uncond[m] * inverseBoxLength[m]) * par.boxSize[m];
                 }
             }else {
                 for (int m = 0; m < 3; ++m) {
                     r_init[m] = positions[i + m] - positions[j + m];
                     dif_uncond[m] = uncond_pos[i + m] - uncond_pos[j + m];
                 }
             }

             // prepare for iteration
             double s[3];
             int counter = 0;

             do {
                 double numerator = std::pow(dif_uncond[0],2) + std::pow(dif_uncond[1],2) + std::pow(dif_uncond[2],2) - dist*dist;
                 double denominator = 4.0 * (dif_uncond[0] * r_init[0] + dif_uncond[1] * r_init[1] + dif_uncond[2] * r_init[2]);
		
                 //Calculate SHAKE correction
                 s[0] = r_init[0] * numerator/denominator;
                 s[1] = r_init[1] * numerator/denominator;
                 s[2] = r_init[2] * numerator/denominator;


                 // check again PeriodicBoundaryConditions
                 if (par.applyPBC){
                     for (int i = 0; i < 3; i++){
                         if (uncond_pos[i] - s[0] < 0) uncond_pos[i] += par.boxSize[i];
                         if (uncond_pos[i+3] + s[0] > par.boxSize[i]) uncond_pos[i+3] -= par.boxSize[i];
                     }
                 }

                 //Add / subtract from unconstrained step. Set constrained position as new unconstrained postion for next step
                 uncond_pos[0] -= s[0];
                 uncond_pos[1] -= s[1];
                 uncond_pos[2] -= s[2];
                 uncond_pos[3] += s[0];
                 uncond_pos[4] += s[1];
                 uncond_pos[5] += s[2];

                 //Update dif_uncond with respect to PeriodicBoundaryConditions:
                 int i = j3 - 5;
                 int j = j3 - 2;
                 if (par.applyPBC) {
                     for (int m = 0; m < 3; ++m) {
                         dif_uncond[m] = uncond_pos[i%6 + m] - uncond_pos[j%6 + m];
                         dif_uncond[m] = dif_uncond[m] - nearestInteger(dif_uncond[m] * inverseBoxLength[m]) * par.boxSize[m];
                     }
                 }
                 else {
                     for (int m = 0; m < 3; ++m) {
                         dif_uncond[m] = uncond_pos[j + m] - uncond_pos[i + m];
                     }
                 }

                 //Increase counter to prevent non-termination of shake.
                 counter++;
             } while (std::abs(std::pow(dif_uncond[0],2) + std::pow(dif_uncond[1],2) + std::pow(dif_uncond[2],2) - dist*dist)/(2*dist*dist) > delta && counter < M);

             // termination if SHAKE didn't terminate in M steps
             if (counter >= M) throw std::runtime_error("SHAKE did not Terminate \n ");
	     
             for(unsigned i = 0; i < 6; ++i){
                 //calculate v(t+1/2dt)
                 double temp = uncond_pos[i] - positions[j3 - 5 + i];
		 //Once Again apply Boundary Conditions
                 if (par.applyPBC) temp = temp - nearestInteger(temp * inverseBoxLength[i%3]) * par.boxSize[i%3];
		 //Write Velocity
                 velocities[j3 - 5 + i] = (temp)/par.timeStep;
                 //r(t+dt)
                 positions[j3-5 +i] = uncond_pos[i];
                 // kinetic Energy
                 nextStepKineticEnergy += velocities[j3-5 + i] * velocities[j3-5 + i];
             }


             for(unsigned i = 0; i < 3; ++i){
                 // kinetic Energy for Molecules without rot Energy
                 double oldavg = (oldVelocityAr[i] + oldVelocityAr[i+3])/2;
                 double newavg = (velocities[j3-5+i] + velocities[j3-2+i])/2.;
                 prevStepTranslEnergy += oldavg * oldavg;
                 nextStepTranslEnergy += newavg * newavg;
             }

        } // end if-statement SHAKE
    } // end forloop

    //Update Energies
    prevStepKineticEnergy *= (par.atomicMass / 2.);
    nextStepKineticEnergy *= (par.atomicMass / 2.);
    
    prevStepTranslEnergy *= (par.atomicMass);
    nextStepTranslEnergy *= (par.atomicMass);

    // -----------------------------------------------------------

    
    // halfStepKineticEnergy *= (par.atomicMass / 8.);
    // Overwrite by Phil - cf Cuendet & van Gunsteren 2007, more accurate to average kin erg than vel!!!
    halfStepKineticEnergy = 0.5 * ( prevStepKineticEnergy + nextStepKineticEnergy );
    halfStepTranslEnergy = 0.5 * (prevStepTranslEnergy + nextStepTranslEnergy);
    //
    properties[2] = halfStepTranslEnergy;
    properties[0] = properties[1] + properties[2];

    // used halfStepTranslEnergy for pressure calculation
    double pres = 2. * (halfStepTranslEnergy - vir) / (vol * 3.);
    properties[4] = pres;
    properties[6] = scal;
    properties[5] = halfStepKineticEnergy/fac;
    if (par.mdType == SimulationType::constantTemperature) {
        ekg = nextStepKineticEnergy;
    }

    /* update arrays for averages and fluctuations */
    for (int m = 0; m < numberProperties; m++) {
        averages[m] += properties[m];
        fluctuations[m] += properties[m] * properties[m];
    }

    printOutputForStep(positions, velocities, nstep, time);
    if (par.stopCOMTrans > 0 && (nstep + 1) % par.stopCOMTrans == 0) {
        CenterOfMassCalculator cm;
        cm.removeCenterOfMassTranslation(par.numberAtoms, velocities, par.atomicMass);
    }
}

//=======================================================================================================




void MDRun::printOutputForStep(const std::vector<double> &positions, const std::vector<double> &velocities, int nstep,
                               double time) {
    if (par.trajectoryOutput && (nstep + 1) % par.trajectoryOutputInterval == 0 ) {
        trajectoryWriter.writeOutTrajectoryStep(nstep + 1, positions, velocities);
    }

    if (nstep % propertyHeaderInterval == 0) {
        output.printPropertiesHeader();
    }

    if ((nstep + 1) % par.propertyPrintingInterval == 0 || nstep == 0) {
        output.printProperties(nstep, time, properties);
    }

    /* calculate and print center of mass motion
     * once in comPrintingInterval steps, at time t-dt/2
     * The positions must be back-calculated for t-dt/2, because of the time shift between x and v (leap-frog)
     */
    if ((nstep + 1) % comPrintingInterval == 0) {
        for (int j3 = 0; j3 < nat3; j3++) {
            synchronizedPositions[j3] = positions[j3] - velocities[j3] * halfTimeStep;
        }
        CenterOfMassCalculator cm;
        cm.update(par.numberAtoms, synchronizedPositions, velocities, par.atomicMass);
        output.printCenterOfMassAndTranslation(nstep, cm);
    }
}

void MDRun::printAverages(double time) {
    double tspan = par.numberMDSteps;
    for (int m = 0; m < numberProperties; m++) {
        averages[m] = averages[m] / tspan;
        fluctuations[m] = std::sqrt(std::abs(fluctuations[m] / tspan - averages[m] * averages[m]));
    }
    output.printAverages(par.numberMDSteps, time, averages);
    output.printRMSFluctuations(par.numberMDSteps, time, fluctuations);

    // redundant - temperature is now in "properties"
    //    output.printAverageAndRMSTemperature(averages[2] / fac, fluctuations[2] / fac);
}

const AveragedRadialDistribution &MDRun::getRadialDistribution() const {
    return radialDistribution;
}
