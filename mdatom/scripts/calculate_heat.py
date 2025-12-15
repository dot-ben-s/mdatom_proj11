import numpy as np
import matplotlib.pyplot as plt

d1=np.loadtxt("energy_d1.txt")
d2=np.loadtxt("energy_d2.txt")
h1=np.loadtxt("energy_h1.txt")
h2=np.loadtxt("energy_h2.txt")
m1=np.loadtxt("energy_m1.txt")
m2=np.loadtxt("energy_m2.txt")
s1=np.loadtxt("energy_s1.txt")
s2=np.loadtxt("energy_s2.txt")

d1c = d1[len(d1)//2:]
d2c = d2[len(d2)//2:]
h1c = h1[len(h1)//2:]
h2c = h2[len(h2)//2:]
m1c = m1[len(m1)//2:]
m2c = m2[len(m2)//2:]
s1c = s1[len(s1)//2:]
s2c = s2[len(s2)//2:]

meand1 = np.mean(d1c)
meand2 = np.mean(d2c)
meanh1 = np.mean(h1c)
meanh2 = np.mean(h2c)
meanm1 = np.mean(m1c)
meanm2 = np.mean(m2c)
means1 = np.mean(s1c)
means2 = np.mean(s2c)


Temp = [140,142.5]
tempdiff = 2.5
plt.plot(Temp, [meand1,meand2],"-k", label="DefaultLJ")
plt.plot(Temp, [meanh1,meanh2],"-b", label="Harmonic")
plt.plot(Temp, [meanm1,meanm2], "-g", label="Morse")
plt.plot(Temp, [means1,means2], "-m", label="SHAKE")
plt.ylim(-4000,-2000)
plt.text(140,-2300, f"$c_v = \\frac{\delta E}{\delta T}$ = {(meand1-meand2)/tempdiff:.2f}",color="black")
plt.text(140,-2350, f"$c_v = \\frac{\delta E}{\delta T}$ = {(meanh1-meanh2)/tempdiff:.2f}",color="blue")
plt.text(140,-2400, f"$c_v = \\frac{\delta E}{\delta T}$ = {(meanh1-meanh2)/tempdiff:.2f}",color="green")
plt.text(140,-2450, f"$c_v = \\frac{\delta E}{\delta T}$ = {(meanh1-meanh2)/tempdiff:.2f}",color="magenta")

plt.legend()
plt.xlabel("Temperature [K]")
plt.ylabel("Energy [kJ/mol]")
plt.title("Heat Capacity of different simulations")
plt.grid(True)
plt.savefig("HeatCapacity.pdf")
