#ifndef TRAJECTORYFILEWRITER_H
#define TRAJECTORYFILEWRITER_H

#include "MDParameters.h"
#include <string>
#include <vector>
#include <iostream>

/*!
 * This class is responsible for writing out the atom coordinates during a MD simulation.
 */
class TrajectoryFileWriter {
public:
    TrajectoryFileWriter(std::string trajFilename);
    static const int fieldWidth = 15;

    void writeBeforeRun();

    void writeOutTrajectoryStep(int nstep, const std::vector<double> &positions, const std::vector<double> &velocities, std::ios_base::openmode mode = std::ios::out | std::ios::app) const;

private:

    const std::string trajectoryCoordinatesFilename;
};

#endif // TRAJECTORYFILEWRITER_H
