#!/bin/sh
nohup ./run.sh -k 0.9 > run.log 2>&1 & echo $! > run.pid