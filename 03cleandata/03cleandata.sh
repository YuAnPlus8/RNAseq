# trim_galore 进行质控
for i in `ls ../01rawdata/*_1.fq.gz`
do
    trim_galore -j 25 -q 25 --phred33 --length 35 -e 0.1  --output_dir ./ --no_report_file --paired $i ${i%_*}_2.fq.gz 
done