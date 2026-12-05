import sys,json,base64,re
src,dst=sys.argv[1],sys.argv[2]
t=open(src).read()
# find first JSON object
i=t.find('{')
obj,_=json.JSONDecoder().raw_decode(t[i:])
f=obj['files'][0]
c=f.get('content','')
try: d=base64.b64decode(c)
except Exception: d=c.encode()
open(dst,'wb').write(d)
print(dst,len(d),f.get('truncated'))
