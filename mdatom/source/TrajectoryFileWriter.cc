#include "TrajectoryFileWriter.h"
#include "CoordinatesAndVelocitiesInitializer.h" // For MAXTITLE value
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <iomanip>
#include <utility>

using namespace std;

TrajectoryFileWriter::TrajectoryFileWriter(std::string trajFilename)
        : trajectoryCoordinatesFilename(std::move(trajFilename)) {
}

void TrajectoryFileWriter::writeBeforeRun() {
    // Open the file even if we don't write to it (if using xyz trajectory).
    // This deletes it if it exists already.
    ofstream fout1; // trajectory output
    fout1.open(trajectoryCoordinatesFilename, ios::out);
    if (fout1.bad()) {
        throw std::runtime_error("can't open " + trajectoryCoordinatesFilename + "\n");
    }
}

void TrajectoryFileWriter::writeOutTrajectoryStep(int nstep,
                                                  const std::vector<double> &positions,
                                                  const std::vector<double> &velocities,
                                                  std::ios_base::openmode mode) const {
    ofstream fileFW;
    fileFW.open(trajectoryCoordinatesFilename, mode);
    if (fileFW.bad()) {
        throw runtime_error("I/O ERROR: cannot write to file: " + trajectoryCoordinatesFilename + "\n");
    }
    size_t nAtoms = positions.size() / 3;
    fileFW << nAtoms << "\n";
    fileFW << "Step " << nstep << "\n";
    for (size_t atom = 0; atom < nAtoms; ++atom) {
        size_t index = atom * 3;
        // we write one space independent of the fieldwidth, to assure space-delimited fields.
        fileFW
            << "X " << setw(fieldWidth - 1) << setprecision(4) << fixed << positions.at(index)*10.
            << " "  << setw(fieldWidth - 1) << setprecision(4) << fixed << positions.at(index + 1)*10.
            << " "  << setw(fieldWidth - 1) << setprecision(4) << fixed << positions.at(index + 2)*10.
            << " "  << setw(fieldWidth - 1) << setprecision(4) << fixed << velocities.at(index)*10.
            << " "  << setw(fieldWidth - 1) << setprecision(4) << fixed << velocities.at(index + 1)*10.
            << " "  << setw(fieldWidth - 1) << setprecision(4) << fixed << velocities.at(index + 2)*10.
            << "\n";
    }
}
