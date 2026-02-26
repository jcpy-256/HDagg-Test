#!/bin/bash
# full_time=$(date "+%Y-%m-%d-%H-%M-%S")
# sbatch --output="./out/%x_${full_time}_%j.out" ./sub_ic.sh "${full_time}"

full_time=$(date "+%Y-%m-%d-%H-%M-%S")
nohup ./sub_ic.sh "${full_time}" > "../out/HDAGG_IC0_${full_time}.out" 2>&1 &
