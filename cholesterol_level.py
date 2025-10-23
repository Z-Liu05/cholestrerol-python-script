import math
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from math import erf, sqrt


# Calibration to National Center for Health Statistics data
# NHANES the total cholesterol level in the US for the males age between 40 and 60 (both included) in 2021-2022: 18.3% of men (age 40–59) have total cholesterol ≥240 mg/dL
target_probability_ge_240 = 0.183

sigma = 30.0

# Define normal CDF for standard normal
def std_norm_cdf(x):
    return 0.5 * (1 + erf(x / sqrt(2)))

target_cdf = 1 - target_probability_ge_240

lo, hi = -10.0, 10.0
for _ in range(80):
    mid = (lo + hi) / 2
    if std_norm_cdf(mid) < target_cdf:
        lo = mid
    else:
        hi = mid
z = (lo + hi) / 2.0

mu = 240.0 - z * sigma
print(f"Calibrated mean (μ): {mu:.2f}, std (σ): {sigma:.2f}, z: {z:.3f}")


# Generate the distribution
bins = np.arange(50, 401, 5)
edges = np.arange(47.5, 405, 5.0)  

def normal_cdf(x, mu, sigma):
    return 0.5 * (1 + erf((x - mu) / (sigma * sqrt(2))))

# Compute probability for each bin as CDF(right) - CDF(left)
probabilities = []
for i in range(len(edges) - 1):
    left, right = edges[i], edges[i + 1]
    probability = normal_cdf(right, mu, sigma) - normal_cdf(left, mu, sigma)
    probabilities.append(probability)

# Convert to percentages (sum to 100%)
population_perc = np.array(probabilities) / np.sum(probabilities) * 100


# Save to CSV
df = pd.DataFrame({
    "cholesterol_level": bins,
    "population_perc": population_perc
})
df.to_csv("cholesterol_distribution.csv", index=False)
print("CSV saved: cholesterol_distribution.csv")


# Plot the distribution
plt.figure(figsize=(10, 5))
plt.plot(df["cholesterol_level"], df["population_perc"], linewidth=1.8)
plt.xlabel("Total cholesterol (mg/dL)")
plt.ylabel("Population (%)")
plt.title("Distribution of Total Cholesterol — Males Age 40–60 (NHANES Calibrated)")
plt.xlim(50, 400)
plt.grid(True, linestyle=":", linewidth=0.6)

# Arrow pointing to 184 mg/dL
x_arrow = 184
y_arrow = np.interp(x_arrow, df["cholesterol_level"], df["population_perc"])
plt.annotate("184 mg/dL",
             xy=(x_arrow, y_arrow),
             xytext=(x_arrow + 25, y_arrow + 0.5),
             arrowprops=dict(arrowstyle="->", lw=1.3),
             fontsize=10)

plt.tight_layout()
plt.show()
