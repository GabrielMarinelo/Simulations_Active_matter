
#!/bin/sh
nohup ./run.sh > run.log 2>&1 & echo $! > run.pid
