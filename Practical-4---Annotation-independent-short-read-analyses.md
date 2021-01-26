Activate conda marmic2021 and make sure Nonpareil can be executed and investigate the available options. For now, we are going to run Nonpareil using ***the forward read only***. If for some reason, nonpareil doesn't work for you, please follow the instructions at the end of the document.<br>

To run nonpareil:

```
$ nonpareil -s sample-name.fa -T kmer -f fasta -b sample-name -t 10
```
* Note: Nonpareil can be run using sequences in either FastA or FastQ formats (using the -f option). It can also be run using an alignment or kmer approach. The latter method is faster compared to the former. The kmer approach also includes an error correction for fastQ sequences.<br>

Each sample should take ~4-5 minutes to run using the configuration above. Each sample will generate four files: .npo, .npa, .npc, and .npl. What's the difference among them? Once the runs are done, prepare a metadata file for each sample so we can import to R and determine the average coverage values for each sample.

If you successfully installed Nonpareil, once you open R, load the library:
```
library(Nonpareil);
```

Otherwise, you can just install the needed libraries as:

```
install.packages('Nonpareil');
library(Nonpareil);
```
The function below will generate the nonpareil curves:
```
?Nonpareil.curve
```

However, it is very likely you are interested in the Nonpareil curves for more than one sample. The following option is useful in this case:

```
?Nonpareil.set
```

This function needs a metadata file that we already prepared for you: (Make sure the names here also match the names for the .npo files you just generated)

```
File	Name	Col
B.1.npo	S_20110328	"#EF476F"
E.1.npo	S_20110404	"#FFD166"
D.1.npo	S_20110407	"#06D6A0"
A.1.npo	S_20110414	"#118AB2"
C.1.npo	S_20110421	"#073B4C"
F.1.npo	S_20110426	"#50514F"
```
Thus, to generate the curves, I'd use the command below:

```
library(Nonpareil);
samples <- read.table('metadata.tsv', sep='\t', header=TRUE, as.is=TRUE);
attach(samples);
nps <- Nonpareil.set(File, col=Col, labels=Name,
	 plot.opts=list(plot.observed=FALSE));
detach(samples);
summary(nps);
```
Complete the following table using the sample name, average coverage (C), LR, LRstar, and diversity values from the 'nps' object:

| Sample  |  C | LR  | LRstar  |  diversity |
|---|---|---|---|---|
| S_20110328  |   |   |   |   |
| S_20110404  |   |   |   |   |
| S_20110407 |   |   |   |   |
| S_20110414  |   |   |   |   |
| S_20110421   |   |   |   |   |
| S_20110426  |   |   |   |   |

## MASH comparison of metagenomes from Helgoland (2011)

MASH compares sequence similarity between metagenomes/genomes/transcriptomes etc. The output is ‘Mash distance’ between two sequence sets. A higher value indicates that two sets of sequences are less similar to one another. Here we’ll compare six metagenomic datasets from samples collected at different times in 2011 at Helgoland, sequenced with Illumina. The date format is YYYYMMDD. The mash help menus aren’t all that intuitive so I’ve given you just a set of commands to use but feel free to look at the help menus if you’re interested.
Commands:<br>
** Please run mash from the software folder** (you need to exit the marmmic2021 environment)
```
$ mash sketch -p 10  -s 1000 -o mash_reference *.1.fa
```

Why is this first step necessary?

```
$ mash dist -p 10 mash_reference.msh *fa > mash_output.txt
```
Which of the metagenomes are more similar to each other, and which are more different? What might be the biological reason for the differences? Maybe the following command can help “sort” that out:

```
$ awk '{ print $1, $2, 1-$3 }' mash_output.txt |sort -k3
```
* Pro level: Plot the distances among samples using a NMDS approach (tip: create a distance matrix and use libraries such as vegan and ecodist to produce the NDMS plot)

## Extracting and annotating 16S rRNA gene sequences from shotgun metagenomes.
We are going to extract 16S rRNA gene fragments from Illumina short-read metagenomic datasets obtained from Helgoland during 2011.

### I. Needed software.
- SortMeRNA v2.0
- RDP Classifier v2.12
- Krona Tools<br>

**All the software that we are going to be using today is already compiled. We are going to compare the forward reads (i.e., "1") from samples "B" and "F" (so you need to follow the same procedure for both samples).**

### II. Extracting rRNA fragments from short-read metagenomes.

For this section we will use SortMeRNA. This software is an effective strategy for extracting metagenomic 16S rRNA gene fragments. It can be also used to extract 23S, 5S, 18S, etc fragments. 
What other strategies would you use for extracting 16S rRNA gene fragments from metagenomes?
									
The commands for extracting 16S rRNA gene fragments from the two metagenomes should look like this:
```
$ /bioinf/software/sortmerna/sortmerna-2.0/bin/./sortmerna --reads F.1.fa --ref /bioinf/software/sortmerna/sortmerna-2.0/rRNA_databases/silva-bac-16s-id90.fasta,/bioinf/software/sortmerna/sortmerna-2.0/index/silva-bac-16s-db --fastx --aligned F.16SrRNA -v -a 10
```
Each run should take a couple of minutes.

The detected 16S rRNA gene fragments are saved in the .16SrRNA.fa files derived from each metagenomic dataset. How many sequences did you identify as 16S rRNA? Why are these numbers different? and if it was different from what you originally thought… how could you explain it?

### III. Annotating short 16S rRNA gene fragments using RDP classifier

The RDP classifier is a quick and efficient tool to classify 16S rRNA gene sequences but also fragments. The following command will classify the 16S rRNA gene fragments using RDP’s taxonomy for each metagenome:
```
$ java -Xmx1g -jar software/rdp_classifier_2.12/dist/classifier.jar classify -b F.16SrRNA.bootstrap -h F.16SrRNA.tsv -o F.16SrRNA.tsv F.16SrRNA.fa
```

Explore the generated outputs. The .tsv files have a summarized taxonomical annotation for each read. Do you see differences between the two metagenomic datasets? These can be confusing to look at. We can better summarize this information using Krona charts. <br>

### IV. Explore and analyze the annotation of the 16S rRNA gene fragments
An easier approach to visualize the taxonomical annotations is to generate Krona charts that can be opened using any web browser. To generate these charts, use the following command:
```
$ software/KronaTools-2.7/bin/./ImportRDP.pl -o {sample}.tax.html -c {sample}.16SrRNA.tsv
```
Explore the taxonomic composition of the microbial communities from both metagenomic samples by opening the .html files. Which are the main differences between the metagenomic datasets? 

### IV. Extracting and Annotating 16S rRNA genes from PacBio metagenomic samples

Now we are going to extract longer 16S rRNA gene sequences from PacBio HiFI metagenomic datasets **(samples Q and U located in day_3 folder)**. We are going to use a slightly different approach now. First, for detecting 16S rRNA gene sequences we are going to use [barrnap](https://github.com/tseemann/barrnap):
```
barrnap --threads 4 --kingdom bac Q.1.fa | grep "^##gff\\|;product=16S " > Q.ssu.gff
```
The output is a off file but it doesn't contain the .fasta file. For getting the actual sequences, we are going to use BedTools:

```
bedtools getfasta -name  -s -fi day_3/Q.1.fa -bed Q.ssu.gff -fo Q.ssu.all.fa
```

How many sequences did you get? what's the size distribution of genes? Do a taxonomic annotation and compare the results you get from both platforms.

### If nonpareil doesn't work for you...

Please follow the instructions below to install it using Conda:

## bashrc
    
    nano .bashrc

add at end of profile:

    export http_proxy=http://webproxy.mpi-bremen.de:3128
    export https_proxy=https://webproxy.mpi-bremen.de:3128

## Nonpareil

If [Nonpareil](https://github.com/lmrodriguezr/nonpareil) is not already available, install it using conda:

```
$ conda config --add channels defaults
$ conda config --add channels conda-forge
$ conda config --add channels bioconda
$ conda install nonpareil
```