import numpy as np
import matplotlib.pyplot as plt
import scipy.fftpack as spfft

a = [2,4,6,4,7,9,4,6,-3,2]
z = spfft.fft(a)
x = np.arange(0,10)
print(z)

plt.plot(x,a,label="signal")
plt.plot(x,z,label="frequency")
plt.legend()
plt.show()