#featureCounts 基因计数
featureCounts -g gene_id -a ../02ref/genes.gtf -Q 10 --primary -s 0 -p -T 20 -o counts.txt ../04mapping/*.sorted.bam 

#生成计数矩阵，去除 2-6 列 , 根据样本数目，保留相应列
cut -f 1,7- counts.txt | grep -v "^#" | tr '\t' ',' > countmatrix.csv