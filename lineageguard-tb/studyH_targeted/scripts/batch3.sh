cd /workspace/tg/work
while [ ! -f /workspace/tg/pilot/SRR30673514/cpu.txt ]; do sleep 5; done
pkill -f "bash batch2.sh"; sleep 3; pkill -f stream_one.frozen.sh; pkill -f run_stream.py; sleep 2; rm -rf /workspace/tg/tmp/*
for x in bridge:ERR4828229 bridge:ERR4797551 bridge:ERR5918094 pilot:SRR33542748 pilot:ERR4797852 bridge:ERR9029373 bridge:ERR13261679 pilot:ERR1035204 pilot:SRR28351297; do
  d=${x%%:*}; r=${x##*:}; rm -rf /workspace/tg/$d/$r; timeout 1500 /workspace/tg/mamba/envs/tg/bin/python run_stream.py $r $r 60 /workspace/tg/$d; rm -rf /workspace/tg/tmp/*
done
echo ALLDONE
