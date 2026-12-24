import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
sns.set_context('poster')

phi_entire = 8000
df = pd.read_csv("./Ws_" + str(phi_entire) + ".csv")
fig, ax1 = plt.subplots(1, 1)
for i in range(len(df)):
    #ax1.arrow(df["Agg. coeff."][i], df["mu0"][i], 0.5 * df["Speed"][i], 0, head_width = 0.1, width = 0.01, ec = 'k')
    ax1.scatter(df["Agg. coeff."][i], df["mu0"][i], 0.1 * df["Phitot"][i], color='r')
    ax1.scatter(df["Agg. coeff."][i], df["mu0"][i], 500 * df["Speed"][i], facecolors='none', edgecolors = 'g')
ax1.set_xticks([-30.0, -32.0, -35.0, -37.5, -40.0,  -45.0, -50.0, -55])    
ax1.invert_xaxis()
ax1.invert_yaxis()
ax1.set_title("$\phi_{entire}$: " + str(phi_entire))
ax1.set_xlabel("$k_{agg}$")
ax1.set_ylabel("$\mu_{0}$")
print(df)
plt.show()    
