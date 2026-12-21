for i in ../03cleandata/*_1_val_1.fq.gz
do
    sample=$(basename ${i%_1_val_1.fq.gz})
    j=${i/_1_val_1.fq.gz/_2_val_2.fq.gz}
    echo "Mapping $sample"

    hisat2 -p 24 -x ../02ref/genome -1 $i -2 $j --summary-file ./${sample}.stats | \
    samtools view -@ 24 -ShuF 4 -f 2 -q 30 - | \
    samtools sort -@ 24 -o ./${sample}.sorted.bam
    samtools index ./${sample}.sorted.bam
done