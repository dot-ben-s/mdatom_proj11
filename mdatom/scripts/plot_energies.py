#!/usr/bin/env python3

import numpy as np
import matplotlib.pyplot as plt

t = 0
tot = 1
pot = 2
kin = 3

data_d = np.loadtxt("E_default.txt")
data_h = np.loadtxt("E_harmonic.txt")
data_m = np.loadtxt("E_morse.txt")
data_s = np.loadtxt("E_shake.txt")

time = data_d[:,t];


plt.figure(figsize = (15,12))

plt.subplot(2,2,1)
plt.plot(time, data_d[:,tot], "-k", label="Etot")
plt.plot(time, data_d[:,pot], "-m", label="Epot")
plt.plot(time, data_d[:,kin], "-b", label="Ekin")
plt.legend()
plt.xlabel("Time")
plt.ylabel("Energy")
plt.title("Default LJ-Potential")
plt.grid(True)

plt.subplot(2,2,2)
plt.plot(time, data_h[:,tot], "-k", label="Etot")
plt.plot(time, data_h[:,pot], "-m", label="Epot")
plt.plot(time, data_h[:,kin], "-b", label="Ekin")
plt.legend()
plt.xlabel("Time")
plt.ylabel("Energy")
plt.title("Harmonic Potential")
plt.grid(True)

plt.subplot(2,2,3)
plt.plot(time, data_m[:,tot], "-k", label="Etot")
plt.plot(time, data_m[:,pot], "-m", label="Epot")
plt.plot(time, data_m[:,kin], "-b", label="Ekin")
plt.legend()
plt.xlabel("Time")
plt.ylabel("Energy")
plt.title("Morse Potential")
plt.grid(True)

plt.subplot(2,2,4)
plt.plot(time, data_s[:,tot], "-k", label="Etot")
plt.plot(time, data_s[:,pot], "-m", label="Epot")
plt.plot(time, data_s[:,kin], "-b", label="Ekin")
plt.legend()
plt.ylim(-6000,6000)
plt.xlabel("Time")
plt.ylabel("Energy")
plt.title("SHAKE Algorithm")
plt.grid(True)

plt.savefig("Energies.pdf")
