#include "CoordinatesAndVelocitiesInitializer.h"
#include "RandomNumberGenerator.h"
#include <cmath>
#include <stdexcept>
#include <utility>
#include <sstream>
#include "CenterOfMassCalculator.h"

CoordinatesAndVelocitiesInitializer::CoordinatesAndVelocitiesInitializer(MDRunOutput &mdOutput,
                                                                         const MDParameters &parameters,
                                                                         std::string coordinatesFileName)
        : output(mdOutput),
          par(parameters),
          fileName(std::move(coordinatesFileName)) {
}

void CoordinatesAndVelocitiesInitializer::initialize(std::vector<double> &positions, std::vector<double> &velocities) {
    output.printXVInitializationHeader();

    positions.resize(3 * par.numberAtoms);
    velocities.resize(3 * par.numberAtoms);

    std::string title1;
    switch (par.xInitialization) {
        case InitialXVGenerator::generateInitialXV: {
            output.printXInitializationWithLattice();
            generateAtomicConfiguration(positions);
            break;
        }
        case InitialXVGenerator::xvFromAscii: {
            output.printXInitializationFromXYZ();
            readCoordinatesFromXYZFile(positions, 1);
            break;
        }
    }

    switch (par.vInitialization) {
        /*
        * take the velocities from a maxwellian, when required
        */
        case InitialXVGenerator::generateInitialXV: {
            output.printVInitializationWithMaxwellianDistribution();
            generateVelocityDistribution(velocities);
            break;
        }
        case InitialXVGenerator::xvFromAscii: {
            output.printVInitializationFromXYZ();
            readCoordinatesFromXYZFile(velocities, 4);
            break;
        }
    }
}

void CoordinatesAndVelocitiesInitializer::generateAtomicConfiguration(std::vector<double> &positions) {
    /*
        This function puts nat = nbox(1)*nbox(2)*nbox(3) atoms on a periodic lattice, such that nbox(m) atoms will lie along each side (m=1..3) of length box(m).
        The box lies in the positive quadrant with respect to an origin latticeOrigin(1..3), here initialized to zero.
     */

    double latticeOrigin[3];
    double atomSeparation[3];
    int index[3];

    /*
     * initialise variables
     */
    for (int m = 0; m < 3; m++)
        latticeOrigin[m] = 0;
    for (int m = 0; m < 3; m++)
        atomSeparation[m] = par.boxSize[m] / par.numberAtomsOnBoxEdge[m];

    /*
     * put the atoms on a lattice
     */
    int atomIndex = 0;
    for (int nx = 0; nx < par.numberAtomsOnBoxEdge[0]; nx++) {
        index[0] = nx + 1;
        for (int ny = 0; ny < par.numberAtomsOnBoxEdge[1]; ny++) {
            index[1] = ny + 1;
            for (int nz = 0; nz < par.numberAtomsOnBoxEdge[2]; nz++) {
                index[2] = nz + 1;
                // return if the coordinates of all atoms have been set
                if (atomIndex >= par.numberAtoms)
                    return;
                for (int m = 0; m < 3; m++) {
                    positions[3 * atomIndex + m] = latticeOrigin[m] + index[m] * atomSeparation[m];
                }
                atomIndex++;
            }
        }
    }
}

void CoordinatesAndVelocitiesInitializer::generateVelocityDistribution(std::vector<double> &velocities) {
    const double boltzmannConstant = 8.3144598e-3; // units: K^-1 ps^-2 u nm^2
    double sd = sqrt(boltzmannConstant * par.initialTemperature / par.atomicMass);
    // If the target temperature is 0, we can just set all velocities to zero.
    if (par.initialTemperature == 0) {
        for (int i3 = 0; i3 < 3 * par.numberAtoms; ++i3) {
            velocities[i3] = 0.0;
        }
        return;
    }
    // generate initial velocities
    for (int i3 = 0; i3 < 3 * par.numberAtoms; ++i3) {
        velocities[i3] = RandomNumberGenerator::gauss(0.0, sd);
    }
    CenterOfMassCalculator cm(false, true);
    if (par.stopCOMTrans != 0) {
        cm.removeCenterOfMassTranslation(par.numberAtoms, velocities, par.atomicMass);
    }
    cm.calculateVelocityAndKineticEnergy(par.numberAtoms, velocities, par.atomicMass);
    // Don't use cm.getKineticEnergy() because it it the Ekin of the COM, not of the atoms.
    double kineticEnergy = 0;
    for (int i3 = 0; i3 < 3 * par.numberAtoms; ++i3) {
        kineticEnergy += velocities[i3] * velocities[i3];
    }
    kineticEnergy *= par.atomicMass / 2.;
    double ekin0 = 3./2. * par.atomicMass * par.numberAtoms * boltzmannConstant * par.initialTemperature;
    // re-scale the velocities to obtain exactly the right kinetic energy
    double vScale = sqrt(ekin0 / kineticEnergy);
    for (int i3 = 0; i3 < 3 * par.numberAtoms; ++i3) {
        velocities[i3] *= vScale;
    }
}


void CoordinatesAndVelocitiesInitializer::readCoordinatesFromXYZFile(std::vector<double>& outputVector, size_t columnOffset){
    std::ifstream file;
    file.open(fileName);
    size_t nAtom;
    file >> nAtom;
    std::string title, currentLine, unusedBuffer;
    // skip rest of the line
    std::getline(file, unusedBuffer);
    if (nAtom * 3 != outputVector.size()) {
        throw std::runtime_error("Number of atoms in XYZ file does not match the coordinates vector\n");
    // skip rest of the line
    std::getline(file, unusedBuffer);    }
    std::getline(file, title);
    output.printCoordinateFileTitle(title);
    double x, y, z;
    for (size_t iAtom = 0; iAtom != nAtom; ++iAtom) {
        std::getline(file, currentLine);
        std::istringstream inputLine(currentLine);
        for (size_t iCol = 0; iCol != columnOffset; ++iCol) {
            inputLine >> unusedBuffer;
        }
        inputLine >> x >> y >> z;
        if (inputLine.fail()) {
            throw std::runtime_error("Failed to parse XYZ coordinates. Not enough columns?\n");
        }
        outputVector.at(iAtom * 3) = x / 10.;
        outputVector.at(iAtom * 3 + 1) = y / 10.;
        outputVector.at(iAtom * 3 + 2) = z / 10.;
    }
}
