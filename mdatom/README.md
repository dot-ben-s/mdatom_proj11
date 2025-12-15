Content of the mdatom repository
================================

This repository contains the source code for mdatom, a barebone MD engine
used for the ETHZ course "Statistical Physics and Computer Simulation for CSE".

The software provided here is part of the exercises for this course.

## Content
 - This README
 - The file main.cpp (main file for mdatom)
 - Subdirectory source (source code of mdatom)
 - CMakeLists.txt (CMake file for easy installation/compilation)
 - Subdirectory files (input-parameter and initial-configuration
   files for the exercise E9)
 - Subdirectory scripts (helper scripts for the exercise E9)
 - Tar-files source_single and source_quadru (alternative source 
   code with single- or quadruple-precision reals)

## Installation
To install mdatom, you need to have a C++ compiler and CMake installed. 

To compile and test mdatom:
===========================

0. Go to directory "mdatom"
> cd mdatom

1. Create a "build" directory
> mkdir build
> cd build

2. Run "CMake"
> cmake ..

3. Compile the program
> make

4. Run the program
> mdatom mdatom_input_file [coordinate_file] > output
e.g. in a dubdirectory test: 
../build/mdatom ../files/params_1A.inp ../files/initial_1A.xyz

