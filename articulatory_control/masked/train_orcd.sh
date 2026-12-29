#!/bin/bash
# Trains one network. Submit both to compare them: sbatch --export=ALL,KIND=flow masked/train_orcd.sh ; sbatch --export=ALL,KIND=square masked/train_orcd.sh
# Choose the partition and the GPU model by what is free for you (the group's orcd-remote tools: orcd_submit.py --plan). Checkpoints are kept, so a preemptable partition works.
#SBATCH --job-name=masked-train
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
#SBATCH --time=6:00:00
#SBATCH --requeue
#SBATCH --signal=B:USR1@180
#SBATCH --output=%x-%j.out
set -eo pipefail; umask 027
CODE=${CODE:?folder articulatory_control}; RUN=${RUN:?folder for results, not in the home folder}; KIND=${KIND:-flow}
export UV_CACHE_DIR=${UV_CACHE_DIR:-$RUN/uv-cache} UV_LINK_MODE=hardlink
cd "$CODE"; git rev-parse HEAD || true; nvidia-smi -L
"$HOME/.local/bin/uv" run --with torch --with numpy python masked/net.py --data "$RUN/shards" --out "$RUN/masked" --kind "$KIND" --hours 5.8 --width 512 --heads 8 --depth 10 --batch 64 --frames 256 --steps 300000 &
P=$!; trap 'kill -USR1 $P' USR1; set +e; wait $P; C=$?; [ $C -gt 128 ] && { wait $P; C=$?; }          # the first wait ends at the signal, the second at the checkpoint
[ $C -eq 3 ] && scontrol requeue "$SLURM_JOB_ID"; exit $C
