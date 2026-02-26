#!/bin/bash
# full_time=$(date "+%Y-%m-%d-%H-%M-%S")
# sbatch --output="./out/%x_${full_time}_%j.out" ./sub_ilu.sh "${full_time}"
# --output=HDAGG_${full_time}.out

full_time=$(date "+%Y-%m-%d-%H-%M-%S")
nohup ./sub_ilu.sh "${full_time}" > "../out/HDAGG_ILU_${full_time}.out" 2>&1 &