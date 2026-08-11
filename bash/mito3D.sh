#!/bin/bash

## ========== parameters ==========

src_dir=$(pwd)

interfile="$1"
outfolder="$2"
job_prefix="$3"
fiber_density="$4"
knockin_dis="$5"
no_runs="$6"
conf_num="$7"

chrlensfile="${src_dir}/data/mtDna.csv"
nchrom=1
chrom="chrM"
res=500
start=0
end=16500
threads=1
EXE_PATH="${src_dir}/bin/mito3D"

## ========== command ==========

cmd="$EXE_PATH \
  -i $interfile \
  -nc $nchrom \
  -c $chrom \
  -l $chrlensfile \
  -s $start \
  -e $end \
  -o $outfolder \
  -r $res \
  -j $job_prefix \
  -p $threads \
  -k $knockin_dis \
  -ns $conf_num \
  -v true \
  -vp {capsule,(2250,375)} \
  -lc true \
  -d $fiber_density \
  -nr $no_runs"

echo "$cmd"
$cmd

echo "Done."
