for r1 in ../*_1_val_1.fq.gz; do
  r2="${r1/_1_val_1.fq.gz/_2_val_2.fq.gz}"
  base=$(basename "$r1" "_1_val_1.fq.gz")
  fastp -i "$r1" -I "$r2" -o "${base}_1.fq.gz" -O "${base}_2.fq.gz" -h "${base}.html" -j "${base}.json" -w 10
done

rm *.gz