#!/bin/sh
set -e
gcc -O3 -march=native -o census census.c
gcc -O3 -march=native -o verify2 verify2.c
# quick clean-copy check at 10^7 (full run: ./census 1000000000 data.bin ckpt.txt)
rm -f data.bin ckpt.txt
nice -n 10 ./census 10000000 data.bin ckpt.txt
nice -n 10 ./verify2 10000000
python3 verify.py
