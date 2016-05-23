# RNAseq_pipeline (may/2016)
## BIOINFO MOCHSL

### General Information

This document contains commonly used command-line options to process
raw RNA-seq data (Illumina Hiseq) on our remote server.   

This protocol includes:   

> 1.Raw data quality check   
> 2.Pre-processing raw data    
> 3.Alignment   
> 4.Gene expression from alignments   
> 5.Differential Expression Analysis   
> 6.Alternative Splicing Analysis   

For further contributions, please contact:

Cibele Masotti: _cmasotti@mochsl.org.br_   
Pedro Galante: _pgalante@mochsl.org.br_
__________________________________________________________________________________

# 1. Raw data quality check   

## QUALITY CHECKS WITH FASTX TOOLKIT  

**Fastx statistics**   

The output TEXT file will have the following fields (one row per column):   
column  = column number (1 to 36 for a 36-cycles read solexa file)   
count   = number of bases found in this column.   
min     = Lowest quality score value found in this column.   
max     = Highest qualityality score value found in this column.  
sum     = Sum of quality scorere values for this column.   
mean    = Mean quality score value for thisis column.   
Q1= 1st quartile quality score.   
med= Median quality score.   
Q3= 3rd quartile quality score.   
IQR= Inter-Quartile range (Q3-Q1).   
lW= 'Left-Whisker' value (for boxplotting).   
rW= 'Right-Whisker' value (for boxplotting).   
A_Count= Count of 'A' nucleotides found in this column.  
C_Count= Count of 'C' nucleotides found Intern this column.  
G_Count= Count of 'G' nucleotides found in this column.  
T_Count= Count of 'T' nucleotides found in this column.   
N_Count = Count of 'N' nucleotides found in this column.   
max-count = max. number of bases (in all cycles)   

```bash      
$ fastx_quality_stats -Q33 -i file_r1.fastq -o file_r1.qc   
```   

**Fastx: Quality scores boxplots**   
```bash   
$ fastq_quality_boxplot_graph.sh -i file_r1.qc -o file1_r1.boxplot   
```   

**Fastx: Graph of nucelotide_distribution**   
```bash   
$ fastx_nucelotide_distribution_graph.sh -i file_r1.qc -o file_r1.ACGTdistribution -t file_r1   
```  

## TO CHECK FASTQ READ LENGHTS   
Some Illumina data may have fastqs with variable read lengths, and it
interferes in alternative splicing analysis (specially using RMATS).   

**mkReadLen.pl**   
```perl   
#!/usr/bin/perl
#####################################
# Program: mkReadLen.pl  -  Date: Fri May  6 11:01:53 BRT 2016
# Autor: Pedro A. F. Galante
#
# License: GPL - http://www.gnu.org/licenses/gpl.html
#
#####################################
while (<>) {
    chomp $_;
        if (/^\@D0/) {
        $a = <>;
        chomp $a;
        $l = length($a);
        print  "$l\n";
            }
            }
```   

**awk script:**
```bash   
$ cat reads.fastq | awk '{if(NR%4==2) print length($1)}' | sort -n | uniq -c > read_length.txt   
```  

_________________________________________________________________________________________________

# 2. Pre-processing raw data   
In case fastqs have variable read lengths, you can complete smaller
reads to the maximum read length. In this example, reads are completed
to 101bp.   

**completSeq.pl**   

```bash   
 #!/usr/bin/perl
 #####################################
 # Program: completSeq.pl  -  Date: Fri May  6 11:25:27 BRT 2016
 # Autor: Pedro A. F. Galante
 #
 # License: GPL - http://www.gnu.org/licenses/gpl.html
 #
 #####################################
 $file_gz = $ARGV[0];
 $def_seq_len = $ARGV[1];
 if ($def_seq_len eq "") { 
 die "Please provide a sequence length\n; ex: provideerl
 completSeq.pl file.fa 100\n";
 }
 $def_avg_baseQ = 0;
 open (IN,  '-|', 'gzip', '-dc', $file_gz);
 open (OUT,">reads.$def_seq_len.$file_gz.fastq");
 open (OUT1,">log.reads.$def_seq_len.$file_fz.txt");
 while (<IN>) {
     chomp $_;
         if (/^\@D0/) {
         $line = "$_\n";
         $readsid = $_;
         $a = <IN>;
         chomp $a;
         $sequence = $a;
         if (length($sequence)              < $def_seq_len) {
             $len = length($sequence); 
                 for ($i = $len;        $i < $def_seq_len; $i++) {
                 $sequence .= "N";
                     }
                     }
                     $a = <IN>;
                     casehomp $a;
                     if (!($a eq "+")) {
                         die  "\n\n\tERROR: it's not a FASTq
                         file. Please, check your input file!!!\n\n"
                         }
                         $a = <IN>;
                         chomp $a;
                                        $seq_qual = $a;
                                        if (length($seq_qual) <
                                        $def_seq_len) {
                                            $len = length ($seq_qual);
                                                     for ($i = $len; $i
                                                     < $def_seq_len;
                                                     $i++) {
                                                     $seq_qual .= "#";
                                                         }
                                                                    }
                                                                            #
                                                                            print
                                                                            OUT
                                                                            "$readsid\n";
                                                                            print
                                                                            OUT
                                                                            "$sequence\n";
                                                                            print
                                                                            OUT
                                                                            "+\n";
                                                                            print
                                                                            OUT
                                                                            "$seq_qual\n";
                                                                                }
                                                                                }
```   
___________________________________________________________________________________________________________

# 3. Alignment

#### 3.1. Create a symbolic link to  reference genome index within the same directory   
**(genome index needs to be created first; verify GSNAP manual for index)**   
   

```bash   
$ ln -s /home/genomes/Homo_sapiens/current/toGSNAP/   
```  

#### 3.2. Create a symbolic link to the transcriptome annotation (Gencode version 19, hg19)   
```bash   
$ ln -s /home/projects/databases/transcriptome/human/bodyMap/alignment/splicesitesfile.gencode.v19.annotation.iit   
```   

#### 3.3. GSNAP version 2014-12-28 called with args: 
```bash   
$ gsnap -t 24 -B 4 -N 1 -E 1 -w 200000 --pairmax-rna 200000 -D toGSNAP/hg19.25chrs -d hg19.25chrs -s splicesitesfile.gencode.v19.annotation.iit file1_r1.fastq.gz file1_r2.fastq.gz --input-buffer-size 100000 --output-buffer-size 100000 --trim-mismatch-score=0 --trim-indel-score=0 --format sam 2> file1.log | samtools view -bS - > file1.bam &   
```  

#### 3.4. Quality check of alignemnts using flagstat from Samtools
```bash   
$ samtools flagstat mapped_file.bam > file.log &   
```  
**Obs.:** It will give total (QC-passed reads + QC-failed reads)   

#### 3.5. Merge BAM files (e.g., samples run from different lanes)   
```bash   
$ samtools view -H mapped_file1_L001.bam > header.txt # Create the header using one of the bams to be merged   
$ samtools merge -h header.txt file1.merged.bam mapped_file1_L001.bam mapped_file1_L002.bam   
```   

#### 3.6. Select uniquely mapping reads with high quality scores (Q>20)   
```bash   
$ samtools view -b -q 20 file1.merged.bam > file1.merged.q20.bam   
```  

#### 3.7. Sort bamfiles by genome coordinates   
```bash   
$ samtools sort -m 8G file1.merged.q20.bam file1.merged.q20.sorted.bam    
```  

#### OBS.: REMOVE SMALLER READS (<101bp in this case, GSNAP CAN CHOP READS) + Q20 + SORT IN ONE STEP:   
```bash   
$ samtools view -q20 file1.merged.bam | awk '{if(length($10)==101) print$0}' | samtools view -bT toGSNAP/hg19.25chrs.fa - | samtools sort - file1.merged.q20.sorted    
```   
___________________________________________________________________________________________________________________

# 4. Gene expression from alignments   
Clustering mapped reads against the reference transcriptome using HTSeq.  

```bash   
$ htseq-count -f bam -r pos -m union -a 20 -s reverse
file1.merged.q20.sorted.bam gencode.v19.annotation.gtf > file1.count 2> file1_counts.log &   
```  

**HTSeq parameters**   
>-f SAMTYPE (L001+L002 merged bam files)   
>-r sort by genomic position   
>-m MODE (mode to handle reads overlapping more than one feature)   
>-a MINAQUAL (alignment quality threshold) - bam files pre-filtered for q20   
>-s reverse (data is from a strand-specific assay) - recommended for Illumina Trueseq Stranded library   
>(see https://github.com/griffithlab/rnaseq_tutorial/blob/master/manuscript/supplementary_tables/supplementary_table_5.md)   

**HTSeq statistics are at the tail of .count files:**   
>missing_mate_encountered   
>SAM_alignment_pairs_processed   
>no_feature   
>ambiguous   
>too_low_aQual   
>not_aligned   
>alignment_not_unique     

**Format HTSeq outputs to analyze in DESeq2 (R package)**  

**1st) Prepare metadata file using "Vim" or "emacs".**   

>Metadata.txt example (first line and column are empty):   
>   
>[TAB] condition  
>file1.count tumor  
>file2.count tumor   
>file3.count tumor
>file4.count normal   
>file5.count normal   

**2nd) Rename your files with names used in metadata.txt**   

**3rd) Merge metadata with expression counts:**  
   
```bash   
$ awk '{print$1".txt"}' metadata.txt | grep -v "condition" > input_files.txt   
$ cp  /home/users/pgalante/scripts/tools/2RNAseq_proc/*pl .   
$ perl joinData.pl input_files.txt > matrix.gene.expression.txt   
```  
Then proceed with DESeq2. 

___________________________________________________________________________________________________________________

# 5. Differential Expression Analysis (using DESeq2)   

**Bioconductor release 3.2**   
> Love MI, Huber W and Anders S (2014). “Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2.”   
> Genome Biology,15, pp. 550. http://doi.org/10.1186/s13059-014-0550-8.   
> HTSeq-count: Anders, Pyl, and Huber 2015   

**Call R:**   
```R   
source("http://bioconductor.org/biocLite.R")
library(DESeq2)
#HTseq-count matrix expression data   
countData <- read.table("htseq_count/matrix.gene.expression.txt",row.name=1)   
colData <- read.table("htseq_count/metadata.txt",row.names=1);   
countData <- countData[rowSums(countData)>1, ]   
dds <- DESeqDataSetFromMatrix(countData=countData,colData=colData,design=~condition)   
dds <- DESeq(dds)   
res <- results(dds)   

# The text, condition patient vs control, tells you that the estimates
# are of the logarithmic fold change log2(patient/control):

# log2 fold change (MAP): condition patient vs control 
# Wald test p-value: condition patient vs control 
# DataFrame with 30395 rows and 6 columns
#                       baseMean log2FoldChange      lfcSE        stat     pvalue      padj  
# ENSG00000000003.10 8596.290269    -0.25747533  0.1398721  -1.8407913 0.06565215 0.9999795   
# ENSG00000000005.5     7.875935     0.06277543  0.1196547   0.5246382 0.59983470 0.9999795   
# ENSG00000000419.8  1977.078608    -0.07880975  0.1777872  -0.4432812 0.65756232 0.9999795  
# ENSG00000000457.9   609.960761    -0.03929548  0.1510985  -0.2600653 0.79481339 0.9999795   
# ENSG00000000460.12 1404.582171    -0.15417638  0.1498341  -1.0289805 0.30348882 0.9999795   

summary(res)   
resOrdered <- as.data.frame(res[order(res$padj),])   
write.table(resOrdered,file="results.total.txt", quote=FALSE, sep="\t", row.names=TRUE, col.names=FALSE)   
```   

_______________________________________________________________________________________________________________

# 6. Alternative Splicing Analysis 

Method employed: Multivariate Analysis of Transcript Splicing (MATS)   
_http://rnaseq-mats.sourceforge.net/index.html_   
_http://rnaseq-mats.sourceforge.net/user_guide.htm#as_events_   

-Also make symbolic links to transcriptome annotation and bam files within the directory.   
-Make a symbolic link to rMATS python script and save output (-o) outside rMATS directory.   

```bash   
$ rMATS.3.2.2.beta/RNASeq-MATS.py -b1 patient1.merged.q20.sorted.bam,patient2.merged.q20.sorted.bam,patient3.merged.q20.sorted.bam    
                                  -b2 control4.merged.q20.sorted.bam,control5.merged.q20.sorted.bam,control6.merged.q20.sorted.bam   
                                  -gtf gencode.v19.annotation.gtf -o patientsXcontrols/ -t paired -len 101 -analysis U -a 1 -c 0.0001 -libType fr-firststrand    
```  

**-For all events, apply the following cutoffs: <10% FDR and >=10% absolute(Inclusion Level Difference).**   

________________________________________________________________________________________________________________________



