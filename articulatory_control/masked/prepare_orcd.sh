#!/bin/bash
# Reads recordings with SPARC and writes the items, in 50 parts. Fill in the three paths. Submit with: sbatch masked/prepare_orcd.sh
#SBATCH --job-name=masked-prepare
#SBATCH --array=0-49%8
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=4:00:00
#SBATCH --signal=B:TERM@60
#SBATCH --output=%x-%A_%a.out
set -eo pipefail; umask 027
CODE=${CODE:?folder articulatory_control}; DATA=${DATA:?folder with LibriTTS and alignments}; RUN=${RUN:?folder for results, not in the home folder}
export HF_HOME=${HF_HOME:-$RUN/hf} UV_CACHE_DIR=${UV_CACHE_DIR:-$RUN/uv-cache} UV_LINK_MODE=hardlink
cd "$CODE"; git rev-parse HEAD || true; nvidia-smi -L
[ -s "$RUN/shards/$(printf %04d "$SLURM_ARRAY_TASK_ID").pkl" ] && exit 0
"$HOME/.local/bin/uv" run --with speech-articulatory-coding --with soundfile --with scipy python masked/prepare.py --sound "$DATA/LibriTTS/train-clean-360" --marks "$DATA/alignments/train-clean-360" --out "$RUN/shards" --part "$SLURM_ARRAY_TASK_ID" --parts 50
