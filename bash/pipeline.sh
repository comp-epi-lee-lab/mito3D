#!/bin/bash

src_dir="/home/delafrp/github/mito3D"
## Input Hi-C file, it should be output of juicertools
hicFile="${src_dir}/hic/4DNES3JX38V5-merged_chrM_500.csv"
## Output File for quantile normalized HiC
qnOutFile="${src_dir}/output/mtDna/4DNES3JX38V5_qn.csv"

## Occupancy
v=0.04
## Fiber densidty for the specific occupancy
fd=0.00033953
## ratio of surface-to-surface distance with bead diameter
d=1
## Actual surface-to-surface distance
kd=141.16

## Input specific interaction for null model
nullSpec="${src_dir}/data/null.spec"
## Output folder for null coordinates 
nullOut="${src_dir}/output/mtDna"
## Output file for specific interaction for folding
specOutFile="${src_dir}/data/spec/mtDNA.spec"
## output folder for folded strcture
foldOut="${src_dir}/output/mtDna/fold/"


## Null model generation (Figure 1B, C)
for k in $(seq 1 50); do
  ## Make null model
  ## bash mito3D.sh interfile outfolder jobprefix fiberDensity knockinDist perRunConf totConf

  cmd="bash bash/mito3D.sh "${nullSpec}" "${nullOut}" "job_v${v}_d${d}" "${fd}" "${kd}" 10 10000"
  echo "$cmd"
  $cmd &
  sleep 1

done

wait

## Merging contact maps (Figure 1D)
cmd="python localSrc/mergeHic.py "${nullOut}/hic" "${nullOut}/null.hic""
echo "$cmd"
$cmd

## Bootstrap (Figure 1G)
for k in $(seq 0 9); do
  ## bootStraping
  cmd="python localSrc/bootStrap.py "${nullOut}/ligc" "${nullOut}/bootstrap_results_$k.txt""
  echo "$cmd"
  $cmd &
  sleep 1
done

wait

## Identify specific interactions (Figure 1E, F, and G)
cmd="python localSrc/qnComp.py "${hicFile}" "${nullOut}" "${qnOutFile}" "${specOutFile}""
echo "$cmd"
$cmd
sleep 1


wait

## folded strcture generation (Figure 1H)

for l in $(seq 1 10); do
  ## Make fold model
  ## bash mito3D.sh interfile outfolder jobprefix fiberDensity knockinDist perRunConf totConf

  cmd="bash bash/mito3D.sh "${specOutFile}" "${foldOut}" "job_v${v}_d${d}" "${fd}" "${kd}" 100 2000"
  echo "$cmd"
  $cmd &
  sleep 1
done

wait

cmd="python localSrc/mergeHic.py "${foldOut}/hic" "${foldOut}/fold.hic""
echo "$cmd"
$cmd


# wait
