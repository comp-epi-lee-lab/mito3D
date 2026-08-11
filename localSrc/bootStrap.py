import os
import numpy as np
from multiprocessing import Pool, cpu_count
import sys

# -----------------------------
# 1) Read ligc* files -> arr
# -----------------------------
path = sys.argv[1]
files = [entry.path for entry in os.scandir(path)
         if entry.is_file() and entry.name.startswith("ligc")]

noBeads = 33
tri_size = noBeads * (noBeads - 1) // 2   # strict upper triangle (no diagonal)

rows = []
current = None

for fname in files:
    # print("Reading:", fname)
    with open(fname, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue  # skip empty lines

            if line.startswith("sample"):
                current = np.zeros(tri_size, dtype=int)
                rows.append(current)
            elif line.startswith("weight"):
                continue
            else:
                fields = line.split(",")    # change to "\t" if tab-separated
                i = int(fields[0])
                j = int(fields[1])

                # skip diagonal just in case
                if i == j:
                    continue

                # enforce i < j for upper triangle
                if i > j:
                    i, j = j, i

                idx = i * (noBeads - 1) - i * (i - 1) // 2 + (j - i - 1)
                current[idx] += 1

arr = np.vstack(rows)   # shape: (num_samples, tri_size)

# -----------------------------
# 2) Bootstrap helpers
# -----------------------------
num_pick = 10000    # how many samples to sum each time
noRun = 10000       # how many bootstrap runs

def random_sum(arr, num_pick=num_pick):
    """Randomly pick num_pick rows from arr (without replacement) and sum them."""
    idx = np.random.choice(arr.shape[0], num_pick, replace=False)
    return arr[idx].sum(axis=0)   # 1D vector of length tri_size

def _one_bootstrap(ii):
    """Do one bootstrap and return the vector for this run."""
    global arr, noBeads

    result = random_sum(arr)
    vec = []
    vec.append(f"Bootstrap {ii}")
    for i in range(noBeads):
        for j in range(i + 2, noBeads):
            idx = i * (noBeads - 1) - i * (i - 1) // 2 + (j - i - 1)
            vec.append((i, j, result[idx]/num_pick))
    return vec

# -----------------------------
# 3) Run on multiple CPUs
# -----------------------------
if __name__ == "__main__":
    n_procs = min(cpu_count(), noRun)   # don't use more processes than runs

    with Pool(processes=n_procs) as pool:
        tot = pool.map(_one_bootstrap, range(noRun))

    out_file = sys.argv[2]

    with open(out_file, "w") as f:
        for vec in tot:
            name = vec[0]              # "Bootstrap X"
            f.write(name + "\n")       # write header

            # write each (i, j, freq)
            for (i, j, val) in vec[1:]:
                f.write(f"{i},{j},{val}\n")

            f.write("\n")  # blank line between bootstraps (optional)
