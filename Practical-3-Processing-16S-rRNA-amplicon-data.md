## DADA2 

Before we begin, there's one thing we need to download, which is the formatted silva database used by DADA2 to assign taxonomy. 

    $ cd /bioinf/home/your_username/marmic_NGS2020/day_1/demultiplexed
    $ wget https://zenodo.org/record/3986799/files/silva_nr99_v138_train_set.fa.gz

### 3.1 Processing our data with DADA2
Now to get going with DADA2. DADA2 is a very large software with an entire integrated pipeline that takes raw reads (minus primers and barcodes) as input. It also needs lots of dependencies to do all of its things. So in order to avoid wasting several hours installing it, I have a version of R with everything installed that you'll be using for this practical. 

    $ /home/tfrancis/R-3.6.2/bin/R

and if you're not already there, go to the data:

    > setwd("/bioinf/home/your_username/marmic_NGS2021/day_1/demultiplexed")

Then start dada2:

    > library(dada2)

The first parts of the process are now just preparing the files and file names. Look at the commands and the objects that are produced, and figure out what each one is doing.
    
    > path <- "."
    > fnFs <- sort(list.files(path, pattern="R1.fastq.gz", full.names = TRUE))
    > fnRs <- sort(list.files(path, pattern="R2.fastq.gz", full.names = TRUE))

What are fnFs and fnRs? Think about why we might want to make lists of files. (Remember how we used loops earlier to cycle through lists of files. Maybe in R we won't need to use a loop if we have a vector of items)

    > sample.names <- sapply(strsplit(basename(fnFs), ".R"), `[`, 1)

This one's a bit funny syntactically. Use the `?` to try and figure out what sapply does. The oddest bit is that single square bracket `[`. In R, the square bracket is actually a function much like `+` and `-`! Here it's the subset function. 

Now we have our file names, we can look at the quality values of the reads. Like I said at the beginning, installation of DADA2 wasn't easy, and so in this R installation we don't get plots appearing on screen, we have to write them to file and look at them separately. I know. So we're going to create a pdf of the plot by first opening a pdf file with the `pdf()` command, then run the `plotQualityProfile()` function, then switch off the plotting device.

    > pdf("QualityPlot.pdf")
    > plotQualityProfile(fnFs[1:2])
    > dev.off()

To view the plot, open a new terminal **but don't close R, since we still need it to finish the analysis** and run:

    # Don't forget to add the path to this file!
    $ atril QualityPlot.pdf

Modify the stuff inside the `plotQualityProfile()` function above (re-running the pdf part too) to look at the other samples, and also to look at the reverse reads. How are the scores different between read 1 and read 2? 

Next we want to make file paths for the filtering and trimming step that will be coming up.

    > filtFs <- file.path(path, "filtered", paste0(sample.names, "_F_filt.fastq.gz"))
    > filtRs <- file.path(path, "filtered", paste0(sample.names, "_R_filt.fastq.gz"))
    > names(filtFs) <- sample.names
    > names(filtRs) <- sample.names


Now we move on to actually filtering and quality trimming our reads. Again use `?` to see what filterAndTrim does, and what the various options are here. 

    > out <-  filterAndTrim(fnFs, filtFs, fnRs, filtRs, maxN=0, maxEE=c(5,5), compress=TRUE, multithread=8)

What is maxEE? Feel free to try out other options like truncQ and truncLen to see if they change the output. 
Take a look at what's in the 'out' object and see how it's affected by different trimming parameters.

Now we need to learn the error rates of our data. From the DADA2 documentation:
"The DADA2 algorithm makes use of a parametric error model (err) and every amplicon dataset has a different set of error rates. The `learnErrors` method learns this error model from the data, by alternating estimation of the error rates and inference of sample composition until they converge on a jointly consistent solution. As in many machine-learning problems, the algorithm must begin with an initial guess, for which the maximum possible error rates in this data are used (the error rates if only the most abundant sequence is correct and all the rest are errors)." This step takes a while without producing on-screen output, so don't worry if nothing happens for a good few minutes.

    > errF <- learnErrors(filtFs, multithread=8)
    > errR <- learnErrors(filtRs, multithread=8)

Now we have these errors estimated, we can plot them to see if they're reasonable (try both forward and reverse reads):

    > pdf("ErrorPlot.pdf")
    > plotErrors(errF, nominalQ=TRUE)
    > dev.off()

We saw this in the lecture, but now the estimated errors (black dots and line) might look a bit different. The main reason for this is that our sequences only have seven quality scores associated with them (40, 38, 32, 27, 22, 13, 0), rather than the full 43. This shouldn't make a big difference to our end results though, because 16S amplicon data is generally pretty robust.

Now it's time for the actual dada algorithm (splitting sequences into ASVs):

    > dadaFs <- dada(filtFs, err=errF, multithread=8)
    > dadaRs <- dada(filtRs, err=errR, multithread=8)

Have a look at these objects and see what they tell you about the number of variants. Do the numbers seem sensible?
Next we merge the reads to produce single sequence variants:

    > mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs, verbose=TRUE)

Be careful inspecting this object, it's really big! Have a go at subsetting it using square brackets and use `head()` to inspect just a part of the output.

The next step is to make the ASV table (formatted like a standard OTU table with sequences and counts across samples):

    > seqtab <- makeSequenceTable(mergers)

Then we need to remove chimeric sequences. DADA2 does this by aligning sequences to each other and checking if any have two "parents" - i.e. they match perfectly over some of their length to two different unique sequences. This step also takes a bit of time, so just let it do its thing.

    > seqtab.nochim <- removeBimeraDenovo(seqtab, method="consensus", multithread=8, verbose=TRUE)

Now we need to make sure that we didn't lose too many sequences along the way, because if we did, that would be bad and make our results wrong (because we'd be subsampling our data in a manner that probably introduces bias).
Don't worry about what this code is actually doing (clearly the developer knew what they were doing to come up with this, but I don't). The point is that it gives you a table showing what happened at each step of the pipeline.

    > getN <- function(x) sum(getUniques(x))
    > track <- cbind(out, sapply(dadaFs, getN), sapply(dadaRs, getN), sapply(mergers, getN), rowSums(seqtab.nochim))
    > colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
    > rownames(track) <- sample.names
    > head(track)

How do the numbers look? It's ok to lose a few more to chimeras than the other steps, so long as there's not anywhere else that we lose more than 50% of our reads.
The final step is then to classify the sequences, using the silva database we downloaded before. This also takes a while (half an hour maybe), so again, we might start it and then let it run while we do something else.

    > taxa <- assignTaxonomy(seqtab.nochim, "silva_nr99_v138_train_set.fa.gz", multithread=8)

Now lets save our results, so that we can use them again later without having to do all the calculations again:

    > saveRDS(seqtab.nochim,"seqtab_final.rds")
    > saveRDS(taxa, "taxa_final.rds")

Now that we have these outputs, we need to make them useful! One way to do that is to use the R package phyloseq, which will integrate all kinds of fun things. You can check out the phyloseq/DADA2 interaction on the DADA2 website: https://benjjneb.github.io/dada2/tutorial.html

For now though, we're just going to use a (relatively) simple plotting function to inspect the sequence diversity in our samples. If you get bored you can try and puzzle through what the plot function is doing and start changing things. But if you're not bothered, you still get some nice plots :) 

# If you didn't make it to the plotting stage on Monday, start from here on Tuesday
We're all going to start today by making some plots. Sorry if the full dada processing took too long and you didn't get to run it all yourself. If you didn't, all you missed was running some R code and inspecting big unwieldy tables. 
Start by getting the full processed dada data:
    
    $ cp /bioinf/home/tfrancis/marmic2021/demultiplexed/seqtab_final.rds .
    $ cp /bioinf/home/tfrancis/marmic2021/demultiplexed/taxa_final.rds .

Then R 

    $ /home/tfrancis/R-3.6.2/bin/R

load the data:

    > seqtab.nochim <- readRDS("seqtab_final.rds")
    > taxa <- readRDS("taxa_final.rds")

then do the plotting :)

    library(ggplot2)
    library(reshape2)
    library(RColorBrewer)
    
    plotTaxon <- function(seqtab, taxtable, taxon, min_abund, taxonomicLevel) {
      seqtab <- data.frame(seqtab)
      colnames(seqtab) <- paste(taxtable[, 1], taxtable[, 2], taxtable[, 3], taxtable[, 4], 
      taxtable[, 5], taxtable[, 6], as.character(1:length(taxtable[, 1])), sep="-")
      seqtab <- seqtab[, grep("Chloroplast|Mitochondria", colnames(seqtab), invert=TRUE)]
      seqtab <- seqtab/rowSums(seqtab)
      seqtab <- seqtab[, sapply(seqtab, function(x) max(x)) >= min_abund]
      seqtab$sample <- rownames(seqtab)
      seqtab.m <- melt(seqtab)
      seqtab.m <- seqtab.m[grep(taxon, seqtab.m$variable),]
      seqtab.m$variable <- gsub("NA", "uncultured", seqtab.m$variable)
      seqtab.m$variable <- as.character(seqtab.m$variable)
      seqtab.m$Domain <- sapply(strsplit(seqtab.m$variable, "-"), "[[", 1)
      seqtab.m$Phylum <- sapply(strsplit(seqtab.m$variable, "-"), "[[", 2)
      seqtab.m$Class <- sapply(strsplit(seqtab.m$variable, "-"), "[[", 3)
      seqtab.m$Order <- sapply(strsplit(seqtab.m$variable, "-"), "[[", 4)
      seqtab.m$Family <- sapply(strsplit(seqtab.m$variable, "-"), "[[", 5)
      seqtab.m$Genus <- sapply(strsplit(seqtab.m$variable, "-"), "[[", 6)
      seqtab.m <- cbind(seqtab.m, replicate(1,seqtab.m[colnames(seqtab.m) == taxonomicLevel]))
      colnames(seqtab.m) <- c(colnames(seqtab.m)[1:length(colnames(seqtab.m)) -1], "displayLevel")
      nb.cols <- length(seqtab) - 1
      mycolours <- rep(brewer.pal(12, "Paired"), ceiling(nb.cols/12))
      ggplot(seqtab.m) +
        geom_bar(aes(x=sample, y=value, fill=displayLevel), stat="identity", position="stack") +
        scale_fill_manual(values=mycolours) +
        labs(x="Sample", y="Proportion of Reads", fill=taxonomicLevel) +
        theme_classic() +
        theme(axis.text.x=element_text(angle=45, hjust=1))
    }

So the bit above creates the function called `plotTaxon()`, which we can then use to generate the plots (and view them like we did before). 

    > pdf("Marmic-amplicon-plot.pdf")
    > plotTaxon(seqtab.nochim, taxa, "Bacteroidota", 0.01, "Genus")
    > dev.off()

Once you have your plot, you can open a new terminal (don't quit R because we will want to create different plots for different taxa - just change the file name for the pdf) and run: 

    $ atril Marmic-amplicon-plot.pdf

to view it. Happy plotting!

(Hint - try Deltaproteobacteria and Campilobacterota and see what inferences you can make about your samples)
