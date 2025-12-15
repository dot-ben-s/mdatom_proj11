import numpy as np
import matplotlib.pyplot as plt

distance = np.linspace(0,5,1000)
sigma = 1
epsilon = 1
r0 = 2**(1./6.) * sigma
distance = distance[distance != 0]
sigmarinv = sigma/distance

sigma_ar = np.linspace(0,1,100)
sigma_ar = sigma_ar[sigma_ar != 0]

epsilon_ar = np.linspace(0,1,100)

k =  72 * epsilon / (r0 * r0)
alpha = 3/(5*r0)
LJ = 4*epsilon*(np.power(sigmarinv,12) - np.power(sigmarinv,6))

Harmonic = 0.5  * k*(distance -r0)**2

Morse = 100*epsilon*(1-np.exp(-alpha*(distance-r0)))**2

plt.figure(figsize=(6,6))
plt.plot(distance,LJ, "-k", label="LJ-Potential")
plt.plot(distance, Harmonic, "-b", label = "Harmonic Potential")
plt.plot(distance, Morse, "-g", label="Morse Potential")
plt.plot(sigma_ar, 0.0 * sigma_ar, ":k", lw=1)
plt.vlines(x=r0, ymin=-1, ymax=0, colors='k', ls=':', lw=1)
plt.text(0.5,0.025, "$\\sigma$")
plt.text(r0 + 0.01,-0.5, "$\\epsilon$")

plt.legend()
plt.legend()
plt.ylim(-2,5)
plt.xlim(0.0,3)
plt.xlabel("Distance")
plt.ylabel("Energy")
plt.title("Different Potential functions")
plt.grid(True)

plt.savefig("PotentialEnergies.pdf")
