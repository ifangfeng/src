from nbodykit.lab import cosmology
import matplotlib.pyplot as plt
import numpy as np

c = cosmology.Planck15
#Plin = cosmology.LinearPower(c, redshift=0.,transfer='CLASS')
#Phalo = cosmology.HalofitPower(c, redshift=0.)
Pzel = cosmology.ZeldovichPower(c, redshift=0.)

# initialize the correlation objects
#cf_lin = cosmology.CorrelationFunction(Plin)
#cf_linw = cosmology.cfw(Plin)
#cf_halo = cosmology.CorrelationFunction(Phalo)
#cf_halow1 = cosmology.cfw1(Phalo)
#cf_halow2 = cosmology.cfw2(Phalo)
cf_zel = cosmology.CorrelationFunction(Pzel)
cf_zelw1 = cosmology.cfw1(Pzel)
cf_zelw2 = cosmology.cfw2(Pzel)
#cf_zelw3 = cosmology.cfw3(Pzel)



# plot each kind
r = np.logspace(-1, np.log10(150), 1000)

#plt.plot(r, r**2 * cf_lin(r), label="linear_CLASS")
#plt.plot(r, r**2 * cf_linw(r), label="linearW_Gauss_R2")
#plt.plot(r, r**2 * cf_halo(r), label="halofit")
#plt.plot(r, r**2 * cf_halow1(r), label="halofitW_Gauss_R1")
#plt.plot(r, r**2 * cf_halow2(r), label="halofitW_Gauss_R2")
plt.plot(r, r**2 * cf_zel(r), label="zeldovich",c='k')
#plt.plot(r, r**2 * cf_zelw2(r), label="zeldovichW_Spherical_R10",c='orange')
#plt.plot(r, r**2 * cf_zelw1(r), label="zeldovichW_Gaussian_R10",c='r')
plt.plot(r, r**2 * cf_zelw1(r), label="zeldovichW_Spherical_R10",c='orange',ls='-.')
plt.plot(r, r**2 * cf_zelw2(r), label="zeldovichW_Gaussian_R10",c='r',ls='-')
#plt.plot(r, r**2 * cf_zelw3(r), label="zeldovichW_Guassian_R20",c='y',ls=':')

# format the axes
plt.legend()
plt.xlabel(r"$r$ $[h^{-1} \mathrm{Mpc}]$")
plt.ylabel(r"$r^2 \xi \ [h^{-2} \mathrm{Mpc}^2]$")
plt.show()

