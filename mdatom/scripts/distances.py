import numpy as np
import matplotlib.pyplot as plt


def nint(value):
    """Nearest integer function"""
    return int(value + 0.5) if value > 0 else int(value - 0.5)

def compute_dij(x_values, a):
    xij_values = []
    for i in range(0, len(x_values) - 1, 2):

        xij = x_values[i] - x_values[i+1]
        xij = xij - nint(xij / a) * a
        xij_values.append(xij)
    return np.array(xij_values)

data_d = np.loadtxt("data_cont/coordinates_d.txt")
data_h = np.loadtxt("data_cont/coordinates_h.txt")
data_m = np.loadtxt("data_cont/coordinates_m.txt")
data_s = np.loadtxt("data_cont/coordinates_s.txt")

alen = 10.435
blen = 10.435
clen = 10.435


#Default(Monomers)
x_values_d =data_d[:,0]/10
y_values_d = data_d[:,1]/10
z_values_d = data_d[:,2]/10

xij_d = compute_dij(x_values_d,alen)
yij_d = compute_dij(y_values_d,blen)
zij_d = compute_dij(z_values_d,blen)

distances_d = np.sqrt(xij_d**2 + yij_d**2 + zij_d**2)


x_values_h =data_h[:,0]/10
y_values_h = data_h[:,1]/10
z_values_h = data_h[:,2]/10

xij_h = compute_dij(x_values_h,alen)
yij_h = compute_dij(y_values_h,blen)
zij_h = compute_dij(z_values_h,blen)

distances_h = np.sqrt(xij_h**2 + yij_h**2 + zij_h**2)


x_values_m =data_m[:,0]/10
y_values_m = data_m[:,1]/10
z_values_m = data_m[:,2]/10

xij_m = compute_dij(x_values_m,alen)
yij_m = compute_dij(y_values_m,blen)
zij_m = compute_dij(z_values_m,blen)

distances_m = np.sqrt(xij_m**2 + yij_m**2 + zij_m**2)


x_values_s =data_s[:,0]/10
y_values_s = data_s[:,1]/10
z_values_s = data_s[:,2]/10

xij_s = compute_dij(x_values_s,alen)
yij_s = compute_dij(y_values_s,blen)
zij_s = compute_dij(z_values_s,blen)

distances_s = np.sqrt(xij_s**2 + yij_s**2 + zij_s**2)

plt.figure(figsize=(10, 6))
plt.hist(distances_h, kde=True, color='blue', label='Harmonic Potential', bins=30, stat='density', alpha=0.6)
plt.hist(distances_m, kde=True, color='green', label='Morse Potential', bins=30, stat='density', alpha=0.6)
#sns.histplot(distances_s, kde=True, color='red', label='SHAKE Algoritm', bins=30, stat='density', alpha=0.6)
#sns.histplot(distances_d, kde=True, color='red', label='Default Proframm', bins=30,stat='density', alpha = 0.6)

# for data, color, label in zip([distances_h, distances_m], ['blue', 'green'], ['harmonic', 'morse']):
#     mean = np.mean(data)
#     std = np.std(data)
#     plt.axvline(mean, color=color, linestyle='--', linewidth=1)
#     plt.text(mean + 0.02, 2, f'Mean: {mean:.2f}\nStd: {std:.2f}', color=color)
mean_h = np.mean(distances_h)
mean_m = np.mean(distances_m)
std_h = np.std(distances_h)
std_m = np.std(distances_m)
plt.axvline(mean_h, color='blue', linestyle='--', linewidth=1)
plt.axvline(mean_m, color='green', linestyle='--', linewidth=1)
plt.text(mean_h + 0.02, 0.2, f'Mean: {mean_h:.2f}\nStd: {std_h:.2f}', color='blue')
plt.text(mean_m + 0.02, 0.4, f'Mean: {mean_m:.2f}\nStd: {std_m:.2f}', color='green')

plt.title('Bond-Length Distributions for Harmonic and Morse Potential')
plt.xlabel('Bond Length')
plt.ylabel('Density')
plt.legend()
plt.grid(axis='y', linestyle='--', alpha=0.7)


#plt.show()

plt.savefig("BondDistances.pdf")








