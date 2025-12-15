#ifndef COORDINATESANDVELOCITIESINITIALIZER_H
#define COORDINATESANDVELOCITIESINITIALIZER_H

#include "MDParameters.h"
#include "MDRunOutput.h"
#include <string>
#include <fstream>
#include <vector>

const int MAXTITLE = 200; /* Maximum number of characters for file titles */

/*!
 * This class initializes the coordinates and the velocities from the specifications in the parameters and, optionally, a file.
 * When no coordinate file is needed, coordinatesFileName can be an empty string.
 */
class CoordinatesAndVelocitiesInitializer {
public:
    CoordinatesAndVelocitiesInitializer(MDRunOutput &mdOutput, const MDParameters &parameters,
                                        std::string coordinatesFileName);

    void initialize(std::vector<double> &positions, std::vector<double> &velocities);

    // Reads 3 columns of an XYZ file into output
    // columnOffset specifies the 1st column that should be read (typically 1 to start from the second column)
    void readCoordinatesFromXYZFile(std::vector<double> &outputVector, size_t columnOffset = 1);

private:
    void generateAtomicConfiguration(std::vector<double> &positions);
    void generateVelocityDistribution(std::vector<double> &velocities);

    MDRunOutput &output;
    const MDParameters &par;
    std::string fileName;
    // std::ifstream fin;
};

#endif // COORDINATESANDVELOCITIESINITIALIZER_H