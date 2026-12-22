import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit


# FIAT500 LIIONA DATA, THEN WE NORMALIZE

P_FC_max = 30  # kW

data1 = pd.read_csv("Fiat500Efficiency.csv")
power1 = data1["Power"] / P_FC_max
efficiency1 = data1["Efficiency"] / 100


plt.scatter(power1, efficiency1)
plt.show()


# --- MODEL FITTING ---
# Change the return expression to try different 3-parameter shapes:


def model(u, c1, c2, d1, d2):
    return (c1 * u + c2 * u**2) / (1.0 + d1 * u + d2 * u**2)


# Fit the model to the data (p0 is optional initial guess [a, b, c])
popt, _ = curve_fit(model, power1, efficiency1, p0=[1.0, 1.0, 1.0, 1.0])
c1, c2, d1, d2 = popt


# Compute R^2 to evaluate the fit
eff_pred = model(power1, *popt)
r2 = 1 - np.sum((efficiency1 - eff_pred) ** 2) / \
    np.sum((efficiency1 - np.mean(efficiency1)) ** 2)
print(
    f"Fitted parameters: c1={c1:.6g}, c2={c2:.6g}, d1={d1:.6g} , d2={d2:.6g}| R^2 = {r2:.4f}")

# Plot data + fitted curve
x_fit = np.linspace(power1.min(), power1.max(), 300)
plt.figure()
plt.scatter(power1, efficiency1, label="Mirai data")
plt.plot(x_fit, model(x_fit, *popt), "r-",
         linewidth=2, label=f"Fit ($R^2$={r2:.4f})")
plt.xlabel("Power [kW]")
plt.ylabel("Efficiency [-]")
plt.legend()
plt.grid(True)
plt.show()
