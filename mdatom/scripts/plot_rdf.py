#!/usr/bin/env python3

import numpy as np
import matplotlib.pyplot as plt

t = 0


data_d = np.loadtxt("data_cont/rdf_default.dat")
data_h = np.loadtxt("data_cont/rdf_harmonic.dat")
data_m = np.loadtxt("data_cont/rdf_morse.dat")
data_s = np.loadtxt("data_cont/rdf_shake.dat")

time = data_d[:,t]

plt.figure(figsize = (15,12))

plt.subplot(2,2,1)
plt.plot(time, data_d[:,1], "-k", label="rdf")
plt.legend()
plt.xlabel("Radius")
plt.ylabel("RadialDistributionFunction")
plt.title("Default LJ-Potential")
plt.grid(True)

plt.subplot(2,2,2)
plt.plot(time, data_h[:,1], "-k", label="rdf")
plt.legend()
plt.xlabel("Time")
plt.ylabel("RadialDistributionFunction")
plt.title("Harmonic Potential")
plt.grid(True)

plt.subplot(2,2,3)
plt.plot(time, data_m[:,1], "-k", label="rdf")
plt.legend()
plt.xlabel("Time")
plt.ylabel("RadialDistributionFunction")
plt.title("Morse Potential")
plt.grid(True)

plt.subplot(2,2,4)
plt.plot(time, data_s[:,1], "-k", label="rdf")
plt.legend()
#plt.ylim(-6000,6000)
plt.xlabel("Time")
plt.ylabel("RadialDistributionFunction")
plt.title("SHAKE Algorithm")
plt.grid(True)

plt.savefig("RDF.pdf")
