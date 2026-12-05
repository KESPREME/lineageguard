#!/bin/bash
# usage: stream_one.sh SAMPLE "URL1 URL2" BASES_PER_PAIR TARGET_DEPTH OUTDIR "BYTES1 BYTES2" READ_PAIRS_TOTAL
# v2: range-capped HTTPS download of only the leading bytes needed for N read pairs (resumable, retried),
# held transiently in a temp file, mapped to full H37Rv, temp deleted. Only target reads + summaries kept.
set -uo pipefail
export PATH=/workspace/tg/mamba/envs/tg/bin:$PATH
S=$1; URLS=($2); BPP=$3; DEPTH=$4; O=$5/$S; FB=($6); RP=$7; mkdir -p $O; R=/workspace/tg/ref; TMP=/workspace/tg/tmp/$S; mkdir -p $TMP
G=4411532
N=$(python3 -c "import math;print(min($RP,math.ceil($DEPTH*$G/$BPP)))")
T0=$(date +%s.%N); TOT=0
for k in 0 1; do
  [ -z "${URLS[$k]:-}" ] && continue
  NEED=$(python3 -c "import math;print(min(${FB[$k]}, math.ceil(${FB[$k]}*$N/$RP*1.04)+2000000))")
  F=$TMP/r$k.fq.gz; : > $F
  for try in 1 2 3 4 5 6 7 8; do
    HAVE=$(stat -c %s $F); [ $HAVE -ge $NEED ] && break
    curl -sf --max-time 900 --speed-limit 100000 --speed-time 20 -r $HAVE-$((NEED-1)) "${URLS[$k]}" >> $F
  done
  TOT=$((TOT+$(stat -c %s $F)))
done
T1=$(date +%s.%N)
if [ ${#URLS[@]} -ge 2 ]; then
  bwa mem -t 6 -v 1 -R "@RG\tID:$S\tSM:$S" $R/H37Rv.fa <(gzip -dc $TMP/r0.fq.gz 2>/dev/null | head -n $((4*N))) <(gzip -dc $TMP/r1.fq.gz 2>/dev/null | head -n $((4*N))) 2>$O/bwa.log | samtools sort -@2 -m 600M -o $O/full.bam - 2>/dev/null
else
  bwa mem -t 6 -v 1 -R "@RG\tID:$S\tSM:$S" $R/H37Rv.fa <(gzip -dc $TMP/r0.fq.gz 2>/dev/null | head -n $((8*N))) 2>$O/bwa.log | samtools sort -@2 -m 600M -o $O/full.bam - 2>/dev/null
fi
TMPPEAK=$(du -sb $TMP | cut -f1); rm -rf $TMP
T2=$(date +%s.%N)
samtools index $O/full.bam
samtools flagstat $O/full.bam > $O/flagstat.txt
samtools coverage $O/full.bam > $O/genome_cov.txt
samtools depth -a $O/full.bam | awk '{print $3}' | sort -n | awk '{a[NR]=$1}END{print "median_depth",a[int(NR/2)+1]; c=0; for(i in a) if(a[i]>=5)c++; print "frac_ge5x",c/NR}' > $O/depth_summary.txt
samtools view -b -L $R/regions.bed $O/full.bam > $O/regions.bam && samtools index $O/regions.bam
samtools depth -a -b $R/regions.bed $O/full.bam | gzip > $O/regions_depth.tsv.gz
T3=$(date +%s.%N)
bcftools mpileup -f $R/H37Rv.fa -a AD,DP -q 20 -Q 20 -d 1000 $O/full.bam 2>/dev/null | bcftools call -m --ploidy 1 -v -Ou 2>/dev/null | bcftools norm -f $R/H37Rv.fa -Oz -o $O/genome_sites.vcf.gz 2>/dev/null
T4=$(date +%s.%N)
bcftools mpileup -f $R/H37Rv.fa -a AD,DP -q 20 -Q 20 -d 1000 -R $R/regions.bed $O/regions.bam 2>/dev/null | bcftools call -m --ploidy 1 -Ou 2>/dev/null | bcftools norm -f $R/H37Rv.fa -Oz -o $O/regions_all.vcf.gz 2>/dev/null
T5=$(date +%s.%N)
rm -f $O/full.bam $O/full.bam.bai
PAIRS=$(awk '/primary$/{print int($1/2)}' $O/flagstat.txt)
python3 - <<PY > $O/metrics.tsv
print("sample\tN_pairs_cap\tpairs_obtained\tbytes_downloaded\ttmp_peak_bytes\tt_download_s\tt_map_s\tt_post_s\tt_genome_call_s\tt_region_call_s")
print("$S\t$N\t$PAIRS\t$TOT\t$TMPPEAK\t%.1f\t%.1f\t%.1f\t%.1f\t%.1f"%($T1-$T0,$T2-$T1,$T3-$T2,$T4-$T3,$T5-$T4))
PY
cat $O/metrics.tsv; du -sh $O
