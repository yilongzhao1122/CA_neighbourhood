source bin/env.sh
name="ca4_$1"
tmux new-session -d -s "$name" "cd $N && source bin/env.sh && $P -u bin/launch.py $* >>logs/$1.launch 2>&1"
