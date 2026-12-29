# Masked prediction over plan, movement, and hearing

One network sees three streams on a clock of 10 ms: the plan (sounds with their neighbors, stress, and place), the movement (SPARC's twelve channels, pitch, and loudness), and the hearing (a cochleagram with 48 bands at 1 ms steps). Parts are hidden and predicted from the rest. The design is in issue 17 of the repository. An AI system wrote and ran this code, and no person has checked it.

| File | Use |
|---|---|
| `data.py` | the three streams for one stretch of speech |
| `prepare.py` | items from recordings with aligned sounds (TextGrid) |
| `net.py` | the network, its hidden parts, and its training, with flow matching or squared error |
| `lengths.py` | the same idea for the lengths of the sounds |
| `test.py` | agreement, size, speed, and variety on sentences left out |
| `prepare_orcd.sh`, `train_orcd.sh` | job scripts for a Slurm cluster with GPUs. Never submitted |

The items are Python pickle files. Load only those that you made yourself.
