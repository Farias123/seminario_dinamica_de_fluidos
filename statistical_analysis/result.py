import pandas as pd
import numpy as np
import matplotlib.pyplot as plt


df1 = pd.read_csv("data/residue.csv", header=None)

df1.rename(columns={0: "Número de partículas", 1: "Resíduo da simulação colisional"}, inplace=True)

slope, intercept = np.polyfit(df1["Número de partículas"], df1["Resíduo da simulação colisional"], 1)



N = np.linspace(100000, 500000, 40000)
df1.plot.scatter(x="Número de partículas", y="Resíduo da simulação colisional", label="Dados simulados")
plt.plot(N, intercept + slope * N, label=f"Linear fit - A = {slope:.3f}, B = {intercept:.3f}", color="orange")
plt.title("Diferença entre modelos")
plt.ylim(400000, 500000)

plt.legend()
plt.show()


n_avogadro = 6.0221408*10**23

result_diference_one_million = intercept + slope*1e6
result_diference_one_billion = intercept + slope*1e9
result_diference_one_mole = intercept + slope*n_avogadro

print(result_diference_one_million)
print(result_diference_one_billion)
print(result_diference_one_mole)

n_for_zero_diff = -intercept/slope

print(f"Quantidade de partículas para diff -> 0: {n_for_zero_diff}")
