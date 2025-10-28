import numpy as np
import matplotlib.pyplot as plt

with open("probability_wf_square_per_1a.u.time") as f:
    lines = [line.strip() for line in f if line.strip()]

data = [list(map(float, line.replace(',', ' ').split())) for line in lines]
x = np.array(data[0])
ys = [np.array(row) for row in data[1:]]



plt.figure(figsize=(8, 5))



for i, y in enumerate(ys, start=1):
    n = min(len(x), len(y))
    label = f"time={(i-1)} a.u."
    plt.plot(x[:n], y[:n], label=label)



plt.xlim(-8.0, 7.0)
plt.xlabel('x')
plt.ylabel('probability')
plt.legend(loc='upper right', fontsize=10, frameon=True)
plt.grid(True)
plt.tight_layout()
plt.savefig("probability_time.png", dpi=300)
plt.show()

