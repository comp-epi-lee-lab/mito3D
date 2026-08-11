import pandas as pd
import os
import sys

# Reading files
path = sys.argv[1]
outputPath = sys.argv[2]
print(path)
print(outputPath)
dir_list = os.listdir(path)
noFile = len(dir_list)
print(noFile)

filePath = os.path.join(path,dir_list[0])
merged_df = pd.read_csv(filePath, header=None)
merged_df.rename(columns={0: "i", 1: "j", 2: "freq"}, inplace=True)
for i in range(1,noFile):
    print(i)
    filePath = os.path.join(path, dir_list[i])
    dfNew = pd.read_csv(filePath, header=None)
    dfNew.rename(columns={0: "i", 1: "j", 2: "freq"}, inplace=True)
    merged_df = pd.merge(merged_df, dfNew, on=["i","j"], how='outer')
    merged_df["freq"] = merged_df["freq_x"].fillna(0) + merged_df["freq_y"].fillna(0)
    merged_df = merged_df.drop(columns=['freq_x', 'freq_y'])

merged_df.to_csv(outputPath,index=False, header=False)
