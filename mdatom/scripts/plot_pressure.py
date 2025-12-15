#!/usr/bin/env python3

import numpy as np
import matplotlib.pyplot as plt

t = 0
pres = 1

data_d = np.loadtxt("P_default.txt")
data_h = np.loadtxt("P_harmonic.txt")
data_m = np.loadtxt("P_morse.txt")
data_s = np.loadtxt("P_shake.txt")

time = data_d[:,t]

plt.figure(figsize = (15,12))

plt.subplot(2,2,1)
plt.plot(time, data_d[:,pres], "-k", label="pres")
plt.legend()
plt.ylim(0,40)
plt.xlabel("Time")
plt.ylabel("Pressure")
plt.title("Default LJ-Potential")
plt.grid(True)

plt.subplot(2,2,2)
plt.plot(time, data_h[:,pres], "-k", label="pres")
plt.legend()
plt.ylim(0,40)
plt.xlabel("Time")
plt.ylabel("Pressure")
plt.title("Harmonic Potential")
plt.grid(True)

plt.subplot(2,2,3)
plt.plot(time, data_m[:,pres], "-k", label="pres")
plt.legend()
plt.ylim(0,40)
plt.xlabel("Time")
plt.ylabel("Pressure")
plt.title("Morse Potential")
plt.grid(True)

plt.subplot(2,2,4)
plt.plot(time, data_s[:,pres], "-k", label="pres")
plt.legend()
plt.ylim(0,40)
#plt.ylim(-6000,6000)
plt.xlabel("Time")
plt.ylabel("Pressure")
plt.title("SHAKE Algorithm")
plt.grid(True)

plt.savefig("Pressures.pdf")


