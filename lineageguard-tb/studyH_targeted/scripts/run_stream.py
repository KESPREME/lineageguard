import sys,subprocess,resource,time
lab,run,depth,out=sys.argv[1:5]
rows={}
for f in ['pilot_ena.tsv','bridge_ena.tsv']:
    for l in open('/workspace/tg/work/'+f):
        x=l.rstrip('\n').split('\t'); rows[x[0]]=x
x=rows[run]; urls=' '.join('https://'+u for u in x[1].split(';')); bpp=int(x[3])/int(x[2]); fb=' '.join(x[6].split(';'))
t=time.time()
subprocess.run(['bash','/workspace/tg/work/stream_one.frozen.sh',lab,urls,str(bpp),depth,out,fb,x[2]])
ru=resource.getrusage(resource.RUSAGE_CHILDREN)
open(f'{out}/{lab}/cpu.txt','w').write(f"wall_s\t{time.time()-t:.1f}\ncpu_user_s\t{ru.ru_utime:.1f}\ncpu_sys_s\t{ru.ru_stime:.1f}\nmaxrss_kb\t{ru.ru_maxrss}\nfull_fastq_bytes\t{sum(int(b) for b in x[6].split(';'))}\nread_pairs_total\t{x[2]}\n")
print(open(f'{out}/{lab}/cpu.txt').read(),flush=True)
