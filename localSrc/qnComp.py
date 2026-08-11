import pandas as pd
import numpy as np
import glob
import os
import sys


def fdr_find(p_vals):
    from scipy.stats import rankdata
    ranked_p_values = rankdata(p_vals)
    fdr = p_vals * len(p_vals) / ranked_p_values
    fdr[fdr>1] = 1
    
    return fdr


res = 500

hic_file = sys.argv[1]
inPath = sys.argv[2]
qnFile = sys.argv[3]
specFile = sys.argv[4]

fname = hic_file
matrix = pd.read_csv(fname, sep="\t", header=None, skiprows=2)
matrix.columns = ["i", "j", "fq"]

# binning
matrix["i"] = matrix["i"] / res
matrix["j"] = matrix["j"] / res

d = {}
count = 0
for i in range(10):
    with open(inPath+f"/bootstrap_results_"+str(i)+".txt", "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue  # skip empty lines

            if line.startswith("Bootstrap"):
                count += 1
            else:
                fields = line.split(",")
                i = int(fields[0])
                j = int(fields[1])
                val = float(fields[2])

                key = (i, j)

                if key not in d:
                    d[key] = []

                d[key].append(val)

nullHic = pd.read_csv(inPath+"/null.hic", header = None)
nullHic.columns = ["i", "j", "fq"]
nullHic["fq"] = nullHic["fq"]/500000


# merge with null
mergeDf = pd.merge(matrix, nullHic, on=["i", "j"],
                    suffixes=["_exp", "_null"], how="inner")

# quantile-normalize fq_exp to fq_null distribution
sortNull = mergeDf["fq_null"].sort_values(ascending=False).to_numpy()
mergeDf = mergeDf.sort_values(by="fq_exp", ascending=False)
mergeDf["fq_qn"] = sortNull
mergeDf.sort_values(by=["i","j"],inplace=True)

countPval = []
for _, row in mergeDf.iterrows():
    total = 0
    key = (int(row["i"]), int(row["j"]))
    if key in d:
        total += np.sum(d[key] > row["fq_qn"])

    countPval.append(total/count)

mergeDf["pval"] = countPval
mergeDf["fdr"] = fdr_find(mergeDf["pval"])

mergeDf.to_csv(qnFile, index=False)




mergeDf["genDis"] = mergeDf["j"]-mergeDf["i"]
spec = mergeDf.loc[((mergeDf["fdr"]<0.01) & (mergeDf["genDis"]>2))]
print(qnFile, len(spec)/len(mergeDf), len(spec),len(mergeDf))
df = spec[['i', 'j', 'fq_qn']].copy()
df['i'] = (df["i"]*res).astype(int)
df['j'] = (df["j"]*res).astype(int)
df['chri']="chrM"
df['chrj']="chrM"
df["weight"]=1
dfnew = df[["chri","i","chrj","j","fq_qn", "weight"]].copy()

dfnew.to_csv(specFile, header=False, index=False, sep="\t")
