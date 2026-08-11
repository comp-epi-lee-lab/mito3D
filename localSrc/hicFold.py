import pandas as pd
import sys
import os

src_dir=sys.argv[1]
expNo=sys.argv[2]
vol=sys.argv[3]
dis=sys.argv[4]


fold = pd.read_csv(src_dir+"/output/mtDna/"+vol+"/"+dis+"/"+expNo+"_"+vol+"_"+dis+"_500.hic", header=None)
fold.columns = ["i","j","fq_fold"]
fold["fq_fold"]=fold["fq_fold"]/20000

null = pd.read_csv(src_dir+"/output/mtDna/"+vol+"/"+dis+"/null/"+expNo+"_qn_pval.csv")

mergeDf = pd.merge(null, fold, on=["i","j"], how="outer")
target_dir = os.path.join(src_dir, "sample", os.path.dirname(expNo))
os.makedirs(target_dir, exist_ok=True)
fname = os.path.join(src_dir, "sample", expNo+"_"+vol+"_"+dis+"_500_combine.hic")
mergeDf.to_csv(fname, index=False)