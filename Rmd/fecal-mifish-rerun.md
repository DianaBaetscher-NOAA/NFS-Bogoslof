fecal-mifish-rerun
================
diana baetscher
2026-08-27

NOTE: these are the data we’re using for the manuscript prep
(12/16/2026). It’s possible that we could explore the possibility of
combining data from both sequencing runs if there’s reason to do so at a
later point.

There was obvious signs of cross-contamination from nearshore species
gBlocks that were sequenced on the MiSeq immediately preceding the fur
seal scats.

To have a clean dataset, we reran the same libraries and I’ll process
the data here using the same script as used previously.

1.  remove MiFish primers with cutadapt
2.  perform sequence analysis with dada2

The first steps process the raw sequencing data. To jump to the analysis
in R after curating sequences for taxonomy, load the following libraries
and then begin on line 630.

``` r
library(dplyr)
```

    ## 
    ## Attaching package: 'dplyr'

    ## The following objects are masked from 'package:stats':
    ## 
    ##     filter, lag

    ## The following objects are masked from 'package:base':
    ## 
    ##     intersect, setdiff, setequal, union

``` r
library(tidyr)
library(stringr)
library(ggplot2)
library(tidyverse)
```

    ## ── Attaching core tidyverse packages ──────────────────────── tidyverse 2.0.0 ──
    ## ✔ forcats   1.0.1     ✔ readr     2.2.0
    ## ✔ lubridate 1.9.5     ✔ tibble    3.3.1
    ## ✔ purrr     1.2.2

    ## ── Conflicts ────────────────────────────────────────── tidyverse_conflicts() ──
    ## ✖ dplyr::filter() masks stats::filter()
    ## ✖ dplyr::lag()    masks stats::lag()
    ## ℹ Use the conflicted package (<http://conflicted.r-lib.org/>) to force all conflicts to become errors

``` r
# for adding distribution data
library(rfishbase)
```

## Cutadapt

``` sh
# preliminaries to get cutadapt going
(base) AKCJM140-DB23:20260731_fecalMiFish_rerun diana.baetscher$ conda activate cutadaptenv

DATA=/Users/diana.baetscher/git-repos/NFS-Bogoslof/MiSeq_data/20260731_fecalMiFish_rerun

# below, the first set of () creates an array, containing n elements of the desired trimmed and unique names
NAMELIST=$(ls ${DATA} | sed 's/e*_L001.*//' | uniq)
echo "${NAMELIST}"
```

``` sh
# mkdir /trimmed

# cutadapt remove MiFish primers
for i in ${NAMELIST}; do
   cutadapt --error-rate 0.2 --discard-untrimmed -g GCCGGTAAAACTCGTGCCAGC -G CATAGTGGGGTATCTAATCCCAGTTTG -o trimmed_rerun/${i}_R1.fastq.gz -p trimmed_rerun/${i}_R2.fastq.gz "$DATA/${i}_L001_R1_001.fastq.gz" "$DATA/${i}_L001_R2_001.fastq.gz";
done > cutadapt_rerun.out


# then unzip the reads in the /trimmed directory
pigz -d *gz
```

The cutadapt step looks good. \>99% of reads contained adapters
(primers) and were retained.

Offhand, it looks like there are no empty files, so we’ll proceed with
dada2.

## Dada2 and ASV analysis

``` r
library(dada2)
```

    ## Loading required package: Rcpp

``` r
library(dplyr)
```

``` r
# file location
path <- "/Users/diana.baetscher/git-repos/NFS-Bogoslof/MiSeq_data/trimmed_rerun"

path
```

    ## [1] "/Users/diana.baetscher/git-repos/NFS-Bogoslof/MiSeq_data/trimmed_rerun"

``` r
list.files(path)
```

    ##   [1] "e03719-plate1-a_S1_R1.fastq"    "e03719-plate1-a_S1_R2.fastq"   
    ##   [3] "e03719-plate1-b_S49_R1.fastq"   "e03719-plate1-b_S49_R2.fastq"  
    ##   [5] "e03719-plate2-a_S97_R1.fastq"   "e03719-plate2-a_S97_R2.fastq"  
    ##   [7] "e03719-plate2-b_S145_R1.fastq"  "e03719-plate2-b_S145_R2.fastq" 
    ##   [9] "e03719-plate3-a_S193_R1.fastq"  "e03719-plate3-a_S193_R2.fastq" 
    ##  [11] "e03719-plate3-b_S241_R1.fastq"  "e03719-plate3-b_S241_R2.fastq" 
    ##  [13] "e03720-plate1-a_S2_R1.fastq"    "e03720-plate1-a_S2_R2.fastq"   
    ##  [15] "e03720-plate1-b_S50_R1.fastq"   "e03720-plate1-b_S50_R2.fastq"  
    ##  [17] "e03720-plate2-a_S98_R1.fastq"   "e03720-plate2-a_S98_R2.fastq"  
    ##  [19] "e03720-plate2-b_S146_R1.fastq"  "e03720-plate2-b_S146_R2.fastq" 
    ##  [21] "e03720-plate3-a_S194_R1.fastq"  "e03720-plate3-a_S194_R2.fastq" 
    ##  [23] "e03720-plate3-b_S242_R1.fastq"  "e03720-plate3-b_S242_R2.fastq" 
    ##  [25] "e03721-plate1-a_S3_R1.fastq"    "e03721-plate1-a_S3_R2.fastq"   
    ##  [27] "e03721-plate1-b_S51_R1.fastq"   "e03721-plate1-b_S51_R2.fastq"  
    ##  [29] "e03721-plate2-a_S99_R1.fastq"   "e03721-plate2-a_S99_R2.fastq"  
    ##  [31] "e03721-plate2-b_S147_R1.fastq"  "e03721-plate2-b_S147_R2.fastq" 
    ##  [33] "e03721-plate3-a_S195_R1.fastq"  "e03721-plate3-a_S195_R2.fastq" 
    ##  [35] "e03721-plate3-b_S243_R1.fastq"  "e03721-plate3-b_S243_R2.fastq" 
    ##  [37] "e03722-plate1-a_S4_R1.fastq"    "e03722-plate1-a_S4_R2.fastq"   
    ##  [39] "e03722-plate1-b_S52_R1.fastq"   "e03722-plate1-b_S52_R2.fastq"  
    ##  [41] "e03722-plate2-a_S100_R1.fastq"  "e03722-plate2-a_S100_R2.fastq" 
    ##  [43] "e03722-plate2-b_S148_R1.fastq"  "e03722-plate2-b_S148_R2.fastq" 
    ##  [45] "e03722-plate3-a_S196_R1.fastq"  "e03722-plate3-a_S196_R2.fastq" 
    ##  [47] "e03722-plate3-b_S244_R1.fastq"  "e03722-plate3-b_S244_R2.fastq" 
    ##  [49] "e03723-plate1-a_S5_R1.fastq"    "e03723-plate1-a_S5_R2.fastq"   
    ##  [51] "e03723-plate1-b_S53_R1.fastq"   "e03723-plate1-b_S53_R2.fastq"  
    ##  [53] "e03723-plate2-a_S101_R1.fastq"  "e03723-plate2-a_S101_R2.fastq" 
    ##  [55] "e03723-plate2-b_S149_R1.fastq"  "e03723-plate2-b_S149_R2.fastq" 
    ##  [57] "e03723-plate3-a_S197_R1.fastq"  "e03723-plate3-a_S197_R2.fastq" 
    ##  [59] "e03723-plate3-b_S245_R1.fastq"  "e03723-plate3-b_S245_R2.fastq" 
    ##  [61] "e03724-plate1-a_S6_R1.fastq"    "e03724-plate1-a_S6_R2.fastq"   
    ##  [63] "e03724-plate1-b_S54_R1.fastq"   "e03724-plate1-b_S54_R2.fastq"  
    ##  [65] "e03724-plate2-a_S102_R1.fastq"  "e03724-plate2-a_S102_R2.fastq" 
    ##  [67] "e03724-plate2-b_S150_R1.fastq"  "e03724-plate2-b_S150_R2.fastq" 
    ##  [69] "e03724-plate3-a_S198_R1.fastq"  "e03724-plate3-a_S198_R2.fastq" 
    ##  [71] "e03724-plate3-b_S246_R1.fastq"  "e03724-plate3-b_S246_R2.fastq" 
    ##  [73] "e03725-plate1-a_S7_R1.fastq"    "e03725-plate1-a_S7_R2.fastq"   
    ##  [75] "e03725-plate1-b_S55_R1.fastq"   "e03725-plate1-b_S55_R2.fastq"  
    ##  [77] "e03725-plate2-a_S103_R1.fastq"  "e03725-plate2-a_S103_R2.fastq" 
    ##  [79] "e03725-plate2-b_S151_R1.fastq"  "e03725-plate2-b_S151_R2.fastq" 
    ##  [81] "e03725-plate3-a_S199_R1.fastq"  "e03725-plate3-a_S199_R2.fastq" 
    ##  [83] "e03725-plate3-b_S247_R1.fastq"  "e03725-plate3-b_S247_R2.fastq" 
    ##  [85] "e03726-plate1-a_S8_R1.fastq"    "e03726-plate1-a_S8_R2.fastq"   
    ##  [87] "e03726-plate1-b_S56_R1.fastq"   "e03726-plate1-b_S56_R2.fastq"  
    ##  [89] "e03726-plate2-a_S104_R1.fastq"  "e03726-plate2-a_S104_R2.fastq" 
    ##  [91] "e03726-plate2-b_S152_R1.fastq"  "e03726-plate2-b_S152_R2.fastq" 
    ##  [93] "e03726-plate3-a_S200_R1.fastq"  "e03726-plate3-a_S200_R2.fastq" 
    ##  [95] "e03726-plate3-b_S248_R1.fastq"  "e03726-plate3-b_S248_R2.fastq" 
    ##  [97] "e03727-plate1-a_S9_R1.fastq"    "e03727-plate1-a_S9_R2.fastq"   
    ##  [99] "e03727-plate1-b_S57_R1.fastq"   "e03727-plate1-b_S57_R2.fastq"  
    ## [101] "e03727-plate2-a_S105_R1.fastq"  "e03727-plate2-a_S105_R2.fastq" 
    ## [103] "e03727-plate2-b_S153_R1.fastq"  "e03727-plate2-b_S153_R2.fastq" 
    ## [105] "e03727-plate3-a_S201_R1.fastq"  "e03727-plate3-a_S201_R2.fastq" 
    ## [107] "e03727-plate3-b_S249_R1.fastq"  "e03727-plate3-b_S249_R2.fastq" 
    ## [109] "e03728-plate1-a_S10_R1.fastq"   "e03728-plate1-a_S10_R2.fastq"  
    ## [111] "e03728-plate1-b_S59_R1.fastq"   "e03728-plate1-b_S59_R2.fastq"  
    ## [113] "e03728-plate2-a_S106_R1.fastq"  "e03728-plate2-a_S106_R2.fastq" 
    ## [115] "e03728-plate2-b_S155_R1.fastq"  "e03728-plate2-b_S155_R2.fastq" 
    ## [117] "e03728-plate3-a_S202_R1.fastq"  "e03728-plate3-a_S202_R2.fastq" 
    ## [119] "e03728-plate3-b_S251_R1.fastq"  "e03728-plate3-b_S251_R2.fastq" 
    ## [121] "e03729-plate1-a_S11_R1.fastq"   "e03729-plate1-a_S11_R2.fastq"  
    ## [123] "e03729-plate1-b_S60_R1.fastq"   "e03729-plate1-b_S60_R2.fastq"  
    ## [125] "e03729-plate2-a_S107_R1.fastq"  "e03729-plate2-a_S107_R2.fastq" 
    ## [127] "e03729-plate2-b_S156_R1.fastq"  "e03729-plate2-b_S156_R2.fastq" 
    ## [129] "e03729-plate3-a_S203_R1.fastq"  "e03729-plate3-a_S203_R2.fastq" 
    ## [131] "e03729-plate3-b_S252_R1.fastq"  "e03729-plate3-b_S252_R2.fastq" 
    ## [133] "e03730-plate1-a_S13_R1.fastq"   "e03730-plate1-a_S13_R2.fastq"  
    ## [135] "e03730-plate1-b_S61_R1.fastq"   "e03730-plate1-b_S61_R2.fastq"  
    ## [137] "e03730-plate2-a_S109_R1.fastq"  "e03730-plate2-a_S109_R2.fastq" 
    ## [139] "e03730-plate2-b_S157_R1.fastq"  "e03730-plate2-b_S157_R2.fastq" 
    ## [141] "e03730-plate3-a_S205_R1.fastq"  "e03730-plate3-a_S205_R2.fastq" 
    ## [143] "e03730-plate3-b_S253_R1.fastq"  "e03730-plate3-b_S253_R2.fastq" 
    ## [145] "e03731-plate1-a_S14_R1.fastq"   "e03731-plate1-a_S14_R2.fastq"  
    ## [147] "e03731-plate1-b_S62_R1.fastq"   "e03731-plate1-b_S62_R2.fastq"  
    ## [149] "e03731-plate2-a_S110_R1.fastq"  "e03731-plate2-a_S110_R2.fastq" 
    ## [151] "e03731-plate2-b_S158_R1.fastq"  "e03731-plate2-b_S158_R2.fastq" 
    ## [153] "e03731-plate3-a_S206_R1.fastq"  "e03731-plate3-a_S206_R2.fastq" 
    ## [155] "e03731-plate3-b_S254_R1.fastq"  "e03731-plate3-b_S254_R2.fastq" 
    ## [157] "e03732-plate1-a_S15_R1.fastq"   "e03732-plate1-a_S15_R2.fastq"  
    ## [159] "e03732-plate1-b_S63_R1.fastq"   "e03732-plate1-b_S63_R2.fastq"  
    ## [161] "e03732-plate2-a_S111_R1.fastq"  "e03732-plate2-a_S111_R2.fastq" 
    ## [163] "e03732-plate2-b_S159_R1.fastq"  "e03732-plate2-b_S159_R2.fastq" 
    ## [165] "e03732-plate3-a_S207_R1.fastq"  "e03732-plate3-a_S207_R2.fastq" 
    ## [167] "e03732-plate3-b_S255_R1.fastq"  "e03732-plate3-b_S255_R2.fastq" 
    ## [169] "e03733-plate1-a_S16_R1.fastq"   "e03733-plate1-a_S16_R2.fastq"  
    ## [171] "e03733-plate1-b_S64_R1.fastq"   "e03733-plate1-b_S64_R2.fastq"  
    ## [173] "e03733-plate2-a_S112_R1.fastq"  "e03733-plate2-a_S112_R2.fastq" 
    ## [175] "e03733-plate2-b_S160_R1.fastq"  "e03733-plate2-b_S160_R2.fastq" 
    ## [177] "e03733-plate3-a_S208_R1.fastq"  "e03733-plate3-a_S208_R2.fastq" 
    ## [179] "e03733-plate3-b_S256_R1.fastq"  "e03733-plate3-b_S256_R2.fastq" 
    ## [181] "e03734-plate1-a_S17_R1.fastq"   "e03734-plate1-a_S17_R2.fastq"  
    ## [183] "e03734-plate1-b_S65_R1.fastq"   "e03734-plate1-b_S65_R2.fastq"  
    ## [185] "e03734-plate2-a_S113_R1.fastq"  "e03734-plate2-a_S113_R2.fastq" 
    ## [187] "e03734-plate2-b_S161_R1.fastq"  "e03734-plate2-b_S161_R2.fastq" 
    ## [189] "e03734-plate3-a_S209_R1.fastq"  "e03734-plate3-a_S209_R2.fastq" 
    ## [191] "e03734-plate3-b_S257_R1.fastq"  "e03734-plate3-b_S257_R2.fastq" 
    ## [193] "e03735-plate1-a_S18_R1.fastq"   "e03735-plate1-a_S18_R2.fastq"  
    ## [195] "e03735-plate1-b_S66_R1.fastq"   "e03735-plate1-b_S66_R2.fastq"  
    ## [197] "e03735-plate2-a_S114_R1.fastq"  "e03735-plate2-a_S114_R2.fastq" 
    ## [199] "e03735-plate2-b_S162_R1.fastq"  "e03735-plate2-b_S162_R2.fastq" 
    ## [201] "e03735-plate3-a_S210_R1.fastq"  "e03735-plate3-a_S210_R2.fastq" 
    ## [203] "e03735-plate3-b_S258_R1.fastq"  "e03735-plate3-b_S258_R2.fastq" 
    ## [205] "e03736-plate1-a_S19_R1.fastq"   "e03736-plate1-a_S19_R2.fastq"  
    ## [207] "e03736-plate1-b_S67_R1.fastq"   "e03736-plate1-b_S67_R2.fastq"  
    ## [209] "e03736-plate2-a_S115_R1.fastq"  "e03736-plate2-a_S115_R2.fastq" 
    ## [211] "e03736-plate2-b_S163_R1.fastq"  "e03736-plate2-b_S163_R2.fastq" 
    ## [213] "e03736-plate3-a_S211_R1.fastq"  "e03736-plate3-a_S211_R2.fastq" 
    ## [215] "e03736-plate3-b_S259_R1.fastq"  "e03736-plate3-b_S259_R2.fastq" 
    ## [217] "e03737-plate1-a_S20_R1.fastq"   "e03737-plate1-a_S20_R2.fastq"  
    ## [219] "e03737-plate1-b_S68_R1.fastq"   "e03737-plate1-b_S68_R2.fastq"  
    ## [221] "e03737-plate2-a_S116_R1.fastq"  "e03737-plate2-a_S116_R2.fastq" 
    ## [223] "e03737-plate2-b_S164_R1.fastq"  "e03737-plate2-b_S164_R2.fastq" 
    ## [225] "e03737-plate3-a_S212_R1.fastq"  "e03737-plate3-a_S212_R2.fastq" 
    ## [227] "e03737-plate3-b_S260_R1.fastq"  "e03737-plate3-b_S260_R2.fastq" 
    ## [229] "e03738-plate1-a_S21_R1.fastq"   "e03738-plate1-a_S21_R2.fastq"  
    ## [231] "e03738-plate1-b_S69_R1.fastq"   "e03738-plate1-b_S69_R2.fastq"  
    ## [233] "e03738-plate2-a_S117_R1.fastq"  "e03738-plate2-a_S117_R2.fastq" 
    ## [235] "e03738-plate2-b_S165_R1.fastq"  "e03738-plate2-b_S165_R2.fastq" 
    ## [237] "e03738-plate3-a_S213_R1.fastq"  "e03738-plate3-a_S213_R2.fastq" 
    ## [239] "e03738-plate3-b_S261_R1.fastq"  "e03738-plate3-b_S261_R2.fastq" 
    ## [241] "e03739-plate1-a_S22_R1.fastq"   "e03739-plate1-a_S22_R2.fastq"  
    ## [243] "e03739-plate1-b_S71_R1.fastq"   "e03739-plate1-b_S71_R2.fastq"  
    ## [245] "e03739-plate2-a_S118_R1.fastq"  "e03739-plate2-a_S118_R2.fastq" 
    ## [247] "e03739-plate2-b_S167_R1.fastq"  "e03739-plate2-b_S167_R2.fastq" 
    ## [249] "e03739-plate3-a_S214_R1.fastq"  "e03739-plate3-a_S214_R2.fastq" 
    ## [251] "e03739-plate3-b_S263_R1.fastq"  "e03739-plate3-b_S263_R2.fastq" 
    ## [253] "e03740-plate1-a_S23_R1.fastq"   "e03740-plate1-a_S23_R2.fastq"  
    ## [255] "e03740-plate1-b_S72_R1.fastq"   "e03740-plate1-b_S72_R2.fastq"  
    ## [257] "e03740-plate2-a_S119_R1.fastq"  "e03740-plate2-a_S119_R2.fastq" 
    ## [259] "e03740-plate2-b_S168_R1.fastq"  "e03740-plate2-b_S168_R2.fastq" 
    ## [261] "e03740-plate3-a_S215_R1.fastq"  "e03740-plate3-a_S215_R2.fastq" 
    ## [263] "e03740-plate3-b_S264_R1.fastq"  "e03740-plate3-b_S264_R2.fastq" 
    ## [265] "e03741-plate1-a_S25_R1.fastq"   "e03741-plate1-a_S25_R2.fastq"  
    ## [267] "e03741-plate1-b_S73_R1.fastq"   "e03741-plate1-b_S73_R2.fastq"  
    ## [269] "e03741-plate2-a_S121_R1.fastq"  "e03741-plate2-a_S121_R2.fastq" 
    ## [271] "e03741-plate2-b_S169_R1.fastq"  "e03741-plate2-b_S169_R2.fastq" 
    ## [273] "e03741-plate3-a_S217_R1.fastq"  "e03741-plate3-a_S217_R2.fastq" 
    ## [275] "e03741-plate3-b_S265_R1.fastq"  "e03741-plate3-b_S265_R2.fastq" 
    ## [277] "e03742-plate1-a_S26_R1.fastq"   "e03742-plate1-a_S26_R2.fastq"  
    ## [279] "e03742-plate1-b_S74_R1.fastq"   "e03742-plate1-b_S74_R2.fastq"  
    ## [281] "e03742-plate2-a_S122_R1.fastq"  "e03742-plate2-a_S122_R2.fastq" 
    ## [283] "e03742-plate2-b_S170_R1.fastq"  "e03742-plate2-b_S170_R2.fastq" 
    ## [285] "e03742-plate3-a_S218_R1.fastq"  "e03742-plate3-a_S218_R2.fastq" 
    ## [287] "e03742-plate3-b_S266_R1.fastq"  "e03742-plate3-b_S266_R2.fastq" 
    ## [289] "e03743-plate1-a_S27_R1.fastq"   "e03743-plate1-a_S27_R2.fastq"  
    ## [291] "e03743-plate1-b_S75_R1.fastq"   "e03743-plate1-b_S75_R2.fastq"  
    ## [293] "e03743-plate2-a_S123_R1.fastq"  "e03743-plate2-a_S123_R2.fastq" 
    ## [295] "e03743-plate2-b_S171_R1.fastq"  "e03743-plate2-b_S171_R2.fastq" 
    ## [297] "e03743-plate3-a_S219_R1.fastq"  "e03743-plate3-a_S219_R2.fastq" 
    ## [299] "e03743-plate3-b_S267_R1.fastq"  "e03743-plate3-b_S267_R2.fastq" 
    ## [301] "e03744-plate1-a_S28_R1.fastq"   "e03744-plate1-a_S28_R2.fastq"  
    ## [303] "e03744-plate1-b_S76_R1.fastq"   "e03744-plate1-b_S76_R2.fastq"  
    ## [305] "e03744-plate2-a_S124_R1.fastq"  "e03744-plate2-a_S124_R2.fastq" 
    ## [307] "e03744-plate2-b_S172_R1.fastq"  "e03744-plate2-b_S172_R2.fastq" 
    ## [309] "e03744-plate3-a_S220_R1.fastq"  "e03744-plate3-a_S220_R2.fastq" 
    ## [311] "e03744-plate3-b_S268_R1.fastq"  "e03744-plate3-b_S268_R2.fastq" 
    ## [313] "e03745-plate1-a_S29_R1.fastq"   "e03745-plate1-a_S29_R2.fastq"  
    ## [315] "e03745-plate1-b_S78_R1.fastq"   "e03745-plate1-b_S78_R2.fastq"  
    ## [317] "e03745-plate2-a_S125_R1.fastq"  "e03745-plate2-a_S125_R2.fastq" 
    ## [319] "e03745-plate2-b_S174_R1.fastq"  "e03745-plate2-b_S174_R2.fastq" 
    ## [321] "e03745-plate3-a_S221_R1.fastq"  "e03745-plate3-a_S221_R2.fastq" 
    ## [323] "e03745-plate3-b_S270_R1.fastq"  "e03745-plate3-b_S270_R2.fastq" 
    ## [325] "e03746-plate1-a_S30_R1.fastq"   "e03746-plate1-a_S30_R2.fastq"  
    ## [327] "e03746-plate1-b_S77_R1.fastq"   "e03746-plate1-b_S77_R2.fastq"  
    ## [329] "e03746-plate2-a_S126_R1.fastq"  "e03746-plate2-a_S126_R2.fastq" 
    ## [331] "e03746-plate2-b_S173_R1.fastq"  "e03746-plate2-b_S173_R2.fastq" 
    ## [333] "e03746-plate3-a_S222_R1.fastq"  "e03746-plate3-a_S222_R2.fastq" 
    ## [335] "e03746-plate3-b_S269_R1.fastq"  "e03746-plate3-b_S269_R2.fastq" 
    ## [337] "e03747-plate1-a_S31_R1.fastq"   "e03747-plate1-a_S31_R2.fastq"  
    ## [339] "e03747-plate1-b_S79_R1.fastq"   "e03747-plate1-b_S79_R2.fastq"  
    ## [341] "e03747-plate2-a_S127_R1.fastq"  "e03747-plate2-a_S127_R2.fastq" 
    ## [343] "e03747-plate2-b_S175_R1.fastq"  "e03747-plate2-b_S175_R2.fastq" 
    ## [345] "e03747-plate3-a_S223_R1.fastq"  "e03747-plate3-a_S223_R2.fastq" 
    ## [347] "e03747-plate3-b_S271_R1.fastq"  "e03747-plate3-b_S271_R2.fastq" 
    ## [349] "e03748-plate1-a_S32_R1.fastq"   "e03748-plate1-a_S32_R2.fastq"  
    ## [351] "e03748-plate1-b_S80_R1.fastq"   "e03748-plate1-b_S80_R2.fastq"  
    ## [353] "e03748-plate2-a_S128_R1.fastq"  "e03748-plate2-a_S128_R2.fastq" 
    ## [355] "e03748-plate2-b_S176_R1.fastq"  "e03748-plate2-b_S176_R2.fastq" 
    ## [357] "e03748-plate3-a_S224_R1.fastq"  "e03748-plate3-a_S224_R2.fastq" 
    ## [359] "e03748-plate3-b_S272_R1.fastq"  "e03748-plate3-b_S272_R2.fastq" 
    ## [361] "e03749-plate1-a_S34_R1.fastq"   "e03749-plate1-a_S34_R2.fastq"  
    ## [363] "e03749-plate1-b_S81_R1.fastq"   "e03749-plate1-b_S81_R2.fastq"  
    ## [365] "e03749-plate2-a_S130_R1.fastq"  "e03749-plate2-a_S130_R2.fastq" 
    ## [367] "e03749-plate2-b_S177_R1.fastq"  "e03749-plate2-b_S177_R2.fastq" 
    ## [369] "e03749-plate3-a_S226_R1.fastq"  "e03749-plate3-a_S226_R2.fastq" 
    ## [371] "e03749-plate3-b_S273_R1.fastq"  "e03749-plate3-b_S273_R2.fastq" 
    ## [373] "e03750-plate1-a_S35_R1.fastq"   "e03750-plate1-a_S35_R2.fastq"  
    ## [375] "e03750-plate1-b_S82_R1.fastq"   "e03750-plate1-b_S82_R2.fastq"  
    ## [377] "e03750-plate2-a_S131_R1.fastq"  "e03750-plate2-a_S131_R2.fastq" 
    ## [379] "e03750-plate2-b_S178_R1.fastq"  "e03750-plate2-b_S178_R2.fastq" 
    ## [381] "e03750-plate3-a_S227_R1.fastq"  "e03750-plate3-a_S227_R2.fastq" 
    ## [383] "e03750-plate3-b_S274_R1.fastq"  "e03750-plate3-b_S274_R2.fastq" 
    ## [385] "e03751-plate1-a_S36_R1.fastq"   "e03751-plate1-a_S36_R2.fastq"  
    ## [387] "e03751-plate1-b_S83_R1.fastq"   "e03751-plate1-b_S83_R2.fastq"  
    ## [389] "e03751-plate2-a_S132_R1.fastq"  "e03751-plate2-a_S132_R2.fastq" 
    ## [391] "e03751-plate2-b_S179_R1.fastq"  "e03751-plate2-b_S179_R2.fastq" 
    ## [393] "e03751-plate3-a_S228_R1.fastq"  "e03751-plate3-a_S228_R2.fastq" 
    ## [395] "e03751-plate3-b_S275_R1.fastq"  "e03751-plate3-b_S275_R2.fastq" 
    ## [397] "e03752-plate1-a_S37_R1.fastq"   "e03752-plate1-a_S37_R2.fastq"  
    ## [399] "e03752-plate1-b_S84_R1.fastq"   "e03752-plate1-b_S84_R2.fastq"  
    ## [401] "e03752-plate2-a_S133_R1.fastq"  "e03752-plate2-a_S133_R2.fastq" 
    ## [403] "e03752-plate2-b_S180_R1.fastq"  "e03752-plate2-b_S180_R2.fastq" 
    ## [405] "e03752-plate3-a_S229_R1.fastq"  "e03752-plate3-a_S229_R2.fastq" 
    ## [407] "e03752-plate3-b_S276_R1.fastq"  "e03752-plate3-b_S276_R2.fastq" 
    ## [409] "e03753-plate1-a_S38_R1.fastq"   "e03753-plate1-a_S38_R2.fastq"  
    ## [411] "e03753-plate1-b_S85_R1.fastq"   "e03753-plate1-b_S85_R2.fastq"  
    ## [413] "e03753-plate2-a_S134_R1.fastq"  "e03753-plate2-a_S134_R2.fastq" 
    ## [415] "e03753-plate2-b_S181_R1.fastq"  "e03753-plate2-b_S181_R2.fastq" 
    ## [417] "e03753-plate3-a_S230_R1.fastq"  "e03753-plate3-a_S230_R2.fastq" 
    ## [419] "e03753-plate3-b_S277_R1.fastq"  "e03753-plate3-b_S277_R2.fastq" 
    ## [421] "e03754-plate1-a_S39_R1.fastq"   "e03754-plate1-a_S39_R2.fastq"  
    ## [423] "e03754-plate1-b_S86_R1.fastq"   "e03754-plate1-b_S86_R2.fastq"  
    ## [425] "e03754-plate2-a_S135_R1.fastq"  "e03754-plate2-a_S135_R2.fastq" 
    ## [427] "e03754-plate2-b_S182_R1.fastq"  "e03754-plate2-b_S182_R2.fastq" 
    ## [429] "e03754-plate3-a_S231_R1.fastq"  "e03754-plate3-a_S231_R2.fastq" 
    ## [431] "e03754-plate3-b_S278_R1.fastq"  "e03754-plate3-b_S278_R2.fastq" 
    ## [433] "e03755-plate1-a_S40_R1.fastq"   "e03755-plate1-a_S40_R2.fastq"  
    ## [435] "e03755-plate1-b_S87_R1.fastq"   "e03755-plate1-b_S87_R2.fastq"  
    ## [437] "e03755-plate2-a_S136_R1.fastq"  "e03755-plate2-a_S136_R2.fastq" 
    ## [439] "e03755-plate2-b_S183_R1.fastq"  "e03755-plate2-b_S183_R2.fastq" 
    ## [441] "e03755-plate3-a_S232_R1.fastq"  "e03755-plate3-a_S232_R2.fastq" 
    ## [443] "e03755-plate3-b_S279_R1.fastq"  "e03755-plate3-b_S279_R2.fastq" 
    ## [445] "e03756-plate1-a_S41_R1.fastq"   "e03756-plate1-a_S41_R2.fastq"  
    ## [447] "e03756-plate1-b_S90_R1.fastq"   "e03756-plate1-b_S90_R2.fastq"  
    ## [449] "e03756-plate2-a_S137_R1.fastq"  "e03756-plate2-a_S137_R2.fastq" 
    ## [451] "e03756-plate2-b_S186_R1.fastq"  "e03756-plate2-b_S186_R2.fastq" 
    ## [453] "e03756-plate3-a_S233_R1.fastq"  "e03756-plate3-a_S233_R2.fastq" 
    ## [455] "e03756-plate3-b_S282_R1.fastq"  "e03756-plate3-b_S282_R2.fastq" 
    ## [457] "e03757-plate1-a_S42_R1.fastq"   "e03757-plate1-a_S42_R2.fastq"  
    ## [459] "e03757-plate1-b_S91_R1.fastq"   "e03757-plate1-b_S91_R2.fastq"  
    ## [461] "e03757-plate2-a_S138_R1.fastq"  "e03757-plate2-a_S138_R2.fastq" 
    ## [463] "e03757-plate2-b_S187_R1.fastq"  "e03757-plate2-b_S187_R2.fastq" 
    ## [465] "e03757-plate3-a_S234_R1.fastq"  "e03757-plate3-a_S234_R2.fastq" 
    ## [467] "e03757-plate3-b_S283_R1.fastq"  "e03757-plate3-b_S283_R2.fastq" 
    ## [469] "e03758-plate1-a_S43_R1.fastq"   "e03758-plate1-a_S43_R2.fastq"  
    ## [471] "e03758-plate1-b_S92_R1.fastq"   "e03758-plate1-b_S92_R2.fastq"  
    ## [473] "e03758-plate2-a_S139_R1.fastq"  "e03758-plate2-a_S139_R2.fastq" 
    ## [475] "e03758-plate2-b_S188_R1.fastq"  "e03758-plate2-b_S188_R2.fastq" 
    ## [477] "e03758-plate3-a_S235_R1.fastq"  "e03758-plate3-a_S235_R2.fastq" 
    ## [479] "e03758-plate3-b_S284_R1.fastq"  "e03758-plate3-b_S284_R2.fastq" 
    ## [481] "e03759-plate1-a_S44_R1.fastq"   "e03759-plate1-a_S44_R2.fastq"  
    ## [483] "e03759-plate1-b_S93_R1.fastq"   "e03759-plate1-b_S93_R2.fastq"  
    ## [485] "e03759-plate2-a_S140_R1.fastq"  "e03759-plate2-a_S140_R2.fastq" 
    ## [487] "e03759-plate2-b_S189_R1.fastq"  "e03759-plate2-b_S189_R2.fastq" 
    ## [489] "e03759-plate3-a_S236_R1.fastq"  "e03759-plate3-a_S236_R2.fastq" 
    ## [491] "e03759-plate3-b_S285_R1.fastq"  "e03759-plate3-b_S285_R2.fastq" 
    ## [493] "e03760-plate1-a_S45_R1.fastq"   "e03760-plate1-a_S45_R2.fastq"  
    ## [495] "e03760-plate1-b_S94_R1.fastq"   "e03760-plate1-b_S94_R2.fastq"  
    ## [497] "e03760-plate2-a_S141_R1.fastq"  "e03760-plate2-a_S141_R2.fastq" 
    ## [499] "e03760-plate2-b_S190_R1.fastq"  "e03760-plate2-b_S190_R2.fastq" 
    ## [501] "e03760-plate3-a_S237_R1.fastq"  "e03760-plate3-a_S237_R2.fastq" 
    ## [503] "e03760-plate3-b_S286_R1.fastq"  "e03760-plate3-b_S286_R2.fastq" 
    ## [505] "e03761-plate1-a_S46_R1.fastq"   "e03761-plate1-a_S46_R2.fastq"  
    ## [507] "e03761-plate1-b_S95_R1.fastq"   "e03761-plate1-b_S95_R2.fastq"  
    ## [509] "e03761-plate2-a_S142_R1.fastq"  "e03761-plate2-a_S142_R2.fastq" 
    ## [511] "e03761-plate2-b_S191_R1.fastq"  "e03761-plate2-b_S191_R2.fastq" 
    ## [513] "e03761-plate3-a_S238_R1.fastq"  "e03761-plate3-a_S238_R2.fastq" 
    ## [515] "e03761-plate3-b_S287_R1.fastq"  "e03761-plate3-b_S287_R2.fastq" 
    ## [517] "e03762-plate1-EB_S12_R1.fastq"  "e03762-plate1-EB_S12_R2.fastq" 
    ## [519] "e03762-plate2-EB_S108_R1.fastq" "e03762-plate2-EB_S108_R2.fastq"
    ## [521] "e03762-plate3-EB_S204_R1.fastq" "e03762-plate3-EB_S204_R2.fastq"
    ## [523] "e03763-plate1-EB_S24_R1.fastq"  "e03763-plate1-EB_S24_R2.fastq" 
    ## [525] "e03763-plate2-EB_S120_R1.fastq" "e03763-plate2-EB_S120_R2.fastq"
    ## [527] "e03763-plate3-EB_S216_R1.fastq" "e03763-plate3-EB_S216_R2.fastq"
    ## [529] "e03764-plate1-EB_S33_R1.fastq"  "e03764-plate1-EB_S33_R2.fastq" 
    ## [531] "e03764-plate2-EB_S129_R1.fastq" "e03764-plate2-EB_S129_R2.fastq"
    ## [533] "e03764-plate3-EB_S225_R1.fastq" "e03764-plate3-EB_S225_R2.fastq"
    ## [535] "e03765-plate1-EB_S47_R1.fastq"  "e03765-plate1-EB_S47_R2.fastq" 
    ## [537] "e03765-plate2-EB_S143_R1.fastq" "e03765-plate2-EB_S143_R2.fastq"
    ## [539] "e03765-plate3-EB_S239_R1.fastq" "e03765-plate3-EB_S239_R2.fastq"
    ## [541] "e03766-plate1-EB_S58_R1.fastq"  "e03766-plate1-EB_S58_R2.fastq" 
    ## [543] "e03766-plate2-EB_S154_R1.fastq" "e03766-plate2-EB_S154_R2.fastq"
    ## [545] "e03766-plate3-EB_S250_R1.fastq" "e03766-plate3-EB_S250_R2.fastq"
    ## [547] "e03767-plate1-EB_S70_R1.fastq"  "e03767-plate1-EB_S70_R2.fastq" 
    ## [549] "e03767-plate2-EB_S166_R1.fastq" "e03767-plate2-EB_S166_R2.fastq"
    ## [551] "e03767-plate3-EB_S262_R1.fastq" "e03767-plate3-EB_S262_R2.fastq"
    ## [553] "e03768-plate1-EB_S88_R1.fastq"  "e03768-plate1-EB_S88_R2.fastq" 
    ## [555] "e03768-plate2-EB_S184_R1.fastq" "e03768-plate2-EB_S184_R2.fastq"
    ## [557] "e03768-plate3-EB_S280_R1.fastq" "e03768-plate3-EB_S280_R2.fastq"
    ## [559] "e03769-plate1-FB_S89_R1.fastq"  "e03769-plate1-FB_S89_R2.fastq" 
    ## [561] "e03769-plate2-FB_S185_R1.fastq" "e03769-plate2-FB_S185_R2.fastq"
    ## [563] "e03769-plate3-FB_S281_R1.fastq" "e03769-plate3-FB_S281_R2.fastq"
    ## [565] "filtered"                       "NC-plate1_S48_R1.fastq"        
    ## [567] "NC-plate1_S48_R2.fastq"         "NC-plate2_S144_R1.fastq"       
    ## [569] "NC-plate2_S144_R2.fastq"        "NC-plate3_S240_R1.fastq"       
    ## [571] "NC-plate3_S240_R2.fastq"        "PC-plate1_S96_R1.fastq"        
    ## [573] "PC-plate1_S96_R2.fastq"         "PC-plate2_S192_R1.fastq"       
    ## [575] "PC-plate2_S192_R2.fastq"        "PC-plate3_S288_R1.fastq"       
    ## [577] "PC-plate3_S288_R2.fastq"

``` r
fnFs <- sort(list.files(path, pattern = "_R1.fastq", full.names = TRUE))
fnRs <- sort(list.files(path, pattern = "_R2.fastq", full.names = TRUE))
# Extract sample names, assuming filenames have format: SAMPLENAME_XXX.fastq
sample.names <- sapply(strsplit(basename(fnFs), "_"), `[`, 1)
```

``` r
plotQualityProfile(fnFs[1:2])
```

![](fecal-mifish-rerun_files/figure-gfm/unnamed-chunk-5-1.png)<!-- -->

``` r
plotQualityProfile(fnRs[1:2])
```

![](fecal-mifish-rerun_files/figure-gfm/unnamed-chunk-5-2.png)<!-- -->

Looks like reasonably high quality sequencing data - which coincides
with the MiSeq specs as well.

``` r
# Place filtered files in filtered/ subdirectory
filtFs <- file.path(path, "filtered", paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path(path, "filtered", paste0(sample.names, "_R_filt.fastq.gz"))
names(filtFs) <- sample.names
names(filtRs) <- sample.names
```

These parameters typically need to be tweaked substantially to deal with
data quality (and amplicon length). In this case, I’ve tested relaxing
the truncLen parameter to allow for more reads to merge and now am
increasing the maxEE and removing the truncLen to see if that helps
retain reads.

- removing the truncLen parameter decreased the number of reads
  retained.
- Kim suggested using 100 for both the fwd and rev reads.

``` r
# modify these parameters - sometimes substantially
out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs, 
                     truncLen=c(100,100),
              maxN=0, maxEE=c(2,2), truncQ=c(2,2), rm.phix=TRUE,
              compress=TRUE, multithread=TRUE) 
head(out)
```

    ##                               reads.in reads.out
    ## e03719-plate1-a_S1_R1.fastq      42538     42283
    ## e03719-plate1-b_S49_R1.fastq     39121     38864
    ## e03719-plate2-a_S97_R1.fastq     42201     41611
    ## e03719-plate2-b_S145_R1.fastq    48427     47820
    ## e03719-plate3-a_S193_R1.fastq    28863     28589
    ## e03719-plate3-b_S241_R1.fastq    34303     33993

Although it looks like these filters keep a fair number of reads, the
real test is with the merger step.

``` r
# ensure there are no samples without reads
# as these don't work in the next steps
out %>%
  as.data.frame() %>%
  filter(reads.out <1)
```

    ## [1] reads.in  reads.out
    ## <0 rows> (or 0-length row.names)

``` r
# filter the matrix to retain samples with >0 reads
```

Let’s move fwd with these for now… and come back if there are other
issues.

### Error rates

``` r
# fwd error rates
errF <- learnErrors(filtFs, multithread=TRUE)
```

    ## 101601600 total bases in 1016016 reads from 24 samples will be used for learning the error rates.

``` r
# reverse error rates
errR <- learnErrors(filtRs, multithread=TRUE)
```

    ## 101601600 total bases in 1016016 reads from 24 samples will be used for learning the error rates.

``` r
# plot the erors
p1 <- plotErrors(errF, nominalQ=TRUE)
p2 <- plotErrors(errR, nominalQ=TRUE)

p1
```

    ## Warning: Removed 164 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 164 rows containing missing values or values outside the scale range
    ## (`geom_line()`).

![](fecal-mifish-rerun_files/figure-gfm/unnamed-chunk-8-1.png)<!-- -->

``` r
p2
```

    ## Warning in scale_y_log10(): log-10 transformation introduced infinite values.
    ## Removed 164 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 164 rows containing missing values or values outside the scale range
    ## (`geom_line()`).

![](fecal-mifish-rerun_files/figure-gfm/unnamed-chunk-8-2.png)<!-- -->

### Sample inference

``` r
# I tend to use the pseudo pool option 
# to retain rare ASVs across samples

# forwards
dadaFs <- dada(filtFs, err=errF, multithread=TRUE)
```

    ## Sample 1 - 42283 reads in 8157 unique sequences.
    ## Sample 2 - 38864 reads in 6716 unique sequences.
    ## Sample 3 - 41611 reads in 10740 unique sequences.
    ## Sample 4 - 47820 reads in 11974 unique sequences.
    ## Sample 5 - 28589 reads in 6600 unique sequences.
    ## Sample 6 - 33993 reads in 7359 unique sequences.
    ## Sample 7 - 42594 reads in 7032 unique sequences.
    ## Sample 8 - 43747 reads in 7233 unique sequences.
    ## Sample 9 - 44491 reads in 11903 unique sequences.
    ## Sample 10 - 47256 reads in 10862 unique sequences.
    ## Sample 11 - 26021 reads in 5908 unique sequences.
    ## Sample 12 - 32577 reads in 6067 unique sequences.
    ## Sample 13 - 41045 reads in 8761 unique sequences.
    ## Sample 14 - 53656 reads in 11128 unique sequences.
    ## Sample 15 - 43154 reads in 13409 unique sequences.
    ## Sample 16 - 61232 reads in 16865 unique sequences.
    ## Sample 17 - 27351 reads in 6516 unique sequences.
    ## Sample 18 - 41703 reads in 10358 unique sequences.
    ## Sample 19 - 45761 reads in 8196 unique sequences.
    ## Sample 20 - 56937 reads in 9857 unique sequences.
    ## Sample 21 - 46638 reads in 8864 unique sequences.
    ## Sample 22 - 60252 reads in 10806 unique sequences.
    ## Sample 23 - 30115 reads in 6244 unique sequences.
    ## Sample 24 - 38326 reads in 7467 unique sequences.
    ## Sample 25 - 39466 reads in 10467 unique sequences.
    ## Sample 26 - 50540 reads in 13561 unique sequences.
    ## Sample 27 - 44184 reads in 11772 unique sequences.
    ## Sample 28 - 56243 reads in 15195 unique sequences.
    ## Sample 29 - 29354 reads in 8241 unique sequences.
    ## Sample 30 - 36805 reads in 10359 unique sequences.
    ## Sample 31 - 42209 reads in 8868 unique sequences.
    ## Sample 32 - 43837 reads in 9668 unique sequences.
    ## Sample 33 - 44311 reads in 10035 unique sequences.
    ## Sample 34 - 49578 reads in 12438 unique sequences.
    ## Sample 35 - 23779 reads in 5692 unique sequences.
    ## Sample 36 - 31487 reads in 7136 unique sequences.
    ## Sample 37 - 45261 reads in 9529 unique sequences.
    ## Sample 38 - 42546 reads in 7998 unique sequences.
    ## Sample 39 - 45476 reads in 9997 unique sequences.
    ## Sample 40 - 44676 reads in 8407 unique sequences.
    ## Sample 41 - 26218 reads in 6175 unique sequences.
    ## Sample 42 - 27470 reads in 5672 unique sequences.
    ## Sample 43 - 40008 reads in 9288 unique sequences.
    ## Sample 44 - 45000 reads in 9568 unique sequences.
    ## Sample 45 - 39520 reads in 13819 unique sequences.
    ## Sample 46 - 46067 reads in 14936 unique sequences.
    ## Sample 47 - 23410 reads in 6556 unique sequences.
    ## Sample 48 - 34185 reads in 8187 unique sequences.
    ## Sample 49 - 40593 reads in 6627 unique sequences.
    ## Sample 50 - 38887 reads in 6360 unique sequences.
    ## Sample 51 - 43250 reads in 7485 unique sequences.
    ## Sample 52 - 54675 reads in 9705 unique sequences.
    ## Sample 53 - 28355 reads in 5434 unique sequences.
    ## Sample 54 - 31266 reads in 5953 unique sequences.
    ## Sample 55 - 43408 reads in 9665 unique sequences.
    ## Sample 56 - 40281 reads in 8878 unique sequences.
    ## Sample 57 - 48150 reads in 12710 unique sequences.
    ## Sample 58 - 43145 reads in 11449 unique sequences.
    ## Sample 59 - 28113 reads in 6907 unique sequences.
    ## Sample 60 - 27064 reads in 6762 unique sequences.
    ## Sample 61 - 55548 reads in 9237 unique sequences.
    ## Sample 62 - 41689 reads in 9385 unique sequences.
    ## Sample 63 - 64153 reads in 11765 unique sequences.
    ## Sample 64 - 47165 reads in 12142 unique sequences.
    ## Sample 65 - 39147 reads in 7200 unique sequences.
    ## Sample 66 - 25907 reads in 6788 unique sequences.
    ## Sample 67 - 62953 reads in 8830 unique sequences.
    ## Sample 68 - 47134 reads in 6897 unique sequences.
    ## Sample 69 - 59104 reads in 11815 unique sequences.
    ## Sample 70 - 48227 reads in 9002 unique sequences.
    ## Sample 71 - 34226 reads in 5593 unique sequences.
    ## Sample 72 - 31870 reads in 5261 unique sequences.
    ## Sample 73 - 56913 reads in 9723 unique sequences.
    ## Sample 74 - 55501 reads in 7992 unique sequences.
    ## Sample 75 - 60451 reads in 10856 unique sequences.
    ## Sample 76 - 62258 reads in 9487 unique sequences.
    ## Sample 77 - 35812 reads in 6745 unique sequences.
    ## Sample 78 - 40494 reads in 6358 unique sequences.
    ## Sample 79 - 51471 reads in 7731 unique sequences.
    ## Sample 80 - 55024 reads in 9837 unique sequences.
    ## Sample 81 - 51867 reads in 11730 unique sequences.
    ## Sample 82 - 54432 reads in 14491 unique sequences.
    ## Sample 83 - 33534 reads in 5854 unique sequences.
    ## Sample 84 - 34095 reads in 6970 unique sequences.
    ## Sample 85 - 24142 reads in 5978 unique sequences.
    ## Sample 86 - 44285 reads in 6719 unique sequences.
    ## Sample 87 - 21019 reads in 6241 unique sequences.
    ## Sample 88 - 39659 reads in 7405 unique sequences.
    ## Sample 89 - 12116 reads in 3476 unique sequences.
    ## Sample 90 - 25413 reads in 4487 unique sequences.
    ## Sample 91 - 37270 reads in 5661 unique sequences.
    ## Sample 92 - 39941 reads in 6568 unique sequences.
    ## Sample 93 - 37933 reads in 7326 unique sequences.
    ## Sample 94 - 48208 reads in 9320 unique sequences.
    ## Sample 95 - 24194 reads in 4512 unique sequences.
    ## Sample 96 - 31501 reads in 5803 unique sequences.
    ## Sample 97 - 48703 reads in 7028 unique sequences.
    ## Sample 98 - 44929 reads in 6341 unique sequences.
    ## Sample 99 - 47269 reads in 8620 unique sequences.
    ## Sample 100 - 52355 reads in 10264 unique sequences.
    ## Sample 101 - 29740 reads in 5204 unique sequences.
    ## Sample 102 - 35082 reads in 5390 unique sequences.
    ## Sample 103 - 44813 reads in 6360 unique sequences.
    ## Sample 104 - 36850 reads in 7655 unique sequences.
    ## Sample 105 - 43122 reads in 8930 unique sequences.
    ## Sample 106 - 39451 reads in 10356 unique sequences.
    ## Sample 107 - 26387 reads in 4464 unique sequences.
    ## Sample 108 - 26515 reads in 6393 unique sequences.
    ## Sample 109 - 46629 reads in 12091 unique sequences.
    ## Sample 110 - 46091 reads in 11362 unique sequences.
    ## Sample 111 - 51552 reads in 15315 unique sequences.
    ## Sample 112 - 52214 reads in 15314 unique sequences.
    ## Sample 113 - 29393 reads in 8555 unique sequences.
    ## Sample 114 - 33381 reads in 9447 unique sequences.
    ## Sample 115 - 59705 reads in 11261 unique sequences.
    ## Sample 116 - 42974 reads in 7940 unique sequences.
    ## Sample 117 - 52812 reads in 14344 unique sequences.
    ## Sample 118 - 40215 reads in 11667 unique sequences.
    ## Sample 119 - 32228 reads in 7440 unique sequences.
    ## Sample 120 - 28894 reads in 7311 unique sequences.
    ## Sample 121 - 39503 reads in 12874 unique sequences.
    ## Sample 122 - 38339 reads in 8541 unique sequences.
    ## Sample 123 - 42892 reads in 14084 unique sequences.
    ## Sample 124 - 44229 reads in 10395 unique sequences.
    ## Sample 125 - 26386 reads in 9167 unique sequences.
    ## Sample 126 - 28505 reads in 6739 unique sequences.
    ## Sample 127 - 53488 reads in 13389 unique sequences.
    ## Sample 128 - 42712 reads in 9316 unique sequences.
    ## Sample 129 - 53424 reads in 14181 unique sequences.
    ## Sample 130 - 43180 reads in 11917 unique sequences.
    ## Sample 131 - 31575 reads in 8405 unique sequences.
    ## Sample 132 - 29468 reads in 7249 unique sequences.
    ## Sample 133 - 39556 reads in 8540 unique sequences.
    ## Sample 134 - 40183 reads in 9023 unique sequences.
    ## Sample 135 - 49106 reads in 10322 unique sequences.
    ## Sample 136 - 49285 reads in 12461 unique sequences.
    ## Sample 137 - 29595 reads in 7177 unique sequences.
    ## Sample 138 - 30951 reads in 8044 unique sequences.
    ## Sample 139 - 39646 reads in 10601 unique sequences.
    ## Sample 140 - 40876 reads in 10760 unique sequences.
    ## Sample 141 - 44830 reads in 11711 unique sequences.
    ## Sample 142 - 49065 reads in 14306 unique sequences.
    ## Sample 143 - 28013 reads in 8096 unique sequences.
    ## Sample 144 - 33906 reads in 9592 unique sequences.
    ## Sample 145 - 42523 reads in 14338 unique sequences.
    ## Sample 146 - 46555 reads in 15110 unique sequences.
    ## Sample 147 - 42619 reads in 15246 unique sequences.
    ## Sample 148 - 51061 reads in 17189 unique sequences.
    ## Sample 149 - 26876 reads in 9732 unique sequences.
    ## Sample 150 - 34499 reads in 12076 unique sequences.
    ## Sample 151 - 46215 reads in 7922 unique sequences.
    ## Sample 152 - 44426 reads in 7428 unique sequences.
    ## Sample 153 - 48736 reads in 9893 unique sequences.
    ## Sample 154 - 46469 reads in 9593 unique sequences.
    ## Sample 155 - 29016 reads in 5757 unique sequences.
    ## Sample 156 - 27185 reads in 5400 unique sequences.
    ## Sample 157 - 46721 reads in 11938 unique sequences.
    ## Sample 158 - 46190 reads in 11352 unique sequences.
    ## Sample 159 - 51493 reads in 13751 unique sequences.
    ## Sample 160 - 55195 reads in 14611 unique sequences.
    ## Sample 161 - 29959 reads in 8267 unique sequences.
    ## Sample 162 - 33018 reads in 8868 unique sequences.
    ## Sample 163 - 53589 reads in 10268 unique sequences.
    ## Sample 164 - 45196 reads in 8323 unique sequences.
    ## Sample 165 - 57494 reads in 15898 unique sequences.
    ## Sample 166 - 52725 reads in 13202 unique sequences.
    ## Sample 167 - 36310 reads in 8466 unique sequences.
    ## Sample 168 - 30039 reads in 6536 unique sequences.
    ## Sample 169 - 59510 reads in 8480 unique sequences.
    ## Sample 170 - 47431 reads in 6965 unique sequences.
    ## Sample 171 - 53408 reads in 10614 unique sequences.
    ## Sample 172 - 48421 reads in 8954 unique sequences.
    ## Sample 173 - 36597 reads in 5739 unique sequences.
    ## Sample 174 - 27107 reads in 4804 unique sequences.
    ## Sample 175 - 38469 reads in 12441 unique sequences.
    ## Sample 176 - 42908 reads in 12114 unique sequences.
    ## Sample 177 - 39215 reads in 13392 unique sequences.
    ## Sample 178 - 44368 reads in 14086 unique sequences.
    ## Sample 179 - 23710 reads in 8140 unique sequences.
    ## Sample 180 - 24740 reads in 7438 unique sequences.
    ## Sample 181 - 29076 reads in 5217 unique sequences.
    ## Sample 182 - 36983 reads in 7535 unique sequences.
    ## Sample 183 - 32950 reads in 8459 unique sequences.
    ## Sample 184 - 44789 reads in 12255 unique sequences.
    ## Sample 185 - 24596 reads in 4883 unique sequences.
    ## Sample 186 - 29983 reads in 6529 unique sequences.
    ## Sample 187 - 53739 reads in 8108 unique sequences.
    ## Sample 188 - 38569 reads in 6647 unique sequences.
    ## Sample 189 - 52872 reads in 15610 unique sequences.
    ## Sample 190 - 39740 reads in 10781 unique sequences.
    ## Sample 191 - 40477 reads in 9305 unique sequences.
    ## Sample 192 - 24851 reads in 4908 unique sequences.
    ## Sample 193 - 38565 reads in 8396 unique sequences.
    ## Sample 194 - 50895 reads in 9832 unique sequences.
    ## Sample 195 - 41992 reads in 9465 unique sequences.
    ## Sample 196 - 57093 reads in 12458 unique sequences.
    ## Sample 197 - 23472 reads in 5812 unique sequences.
    ## Sample 198 - 37130 reads in 8180 unique sequences.
    ## Sample 199 - 54453 reads in 11224 unique sequences.
    ## Sample 200 - 50438 reads in 10097 unique sequences.
    ## Sample 201 - 61494 reads in 20016 unique sequences.
    ## Sample 202 - 59792 reads in 19323 unique sequences.
    ## Sample 203 - 44932 reads in 11002 unique sequences.
    ## Sample 204 - 45384 reads in 11856 unique sequences.
    ## Sample 205 - 48444 reads in 13822 unique sequences.
    ## Sample 206 - 47348 reads in 13158 unique sequences.
    ## Sample 207 - 50217 reads in 15110 unique sequences.
    ## Sample 208 - 59579 reads in 17916 unique sequences.
    ## Sample 209 - 35088 reads in 10320 unique sequences.
    ## Sample 210 - 38824 reads in 11524 unique sequences.
    ## Sample 211 - 41327 reads in 8109 unique sequences.
    ## Sample 212 - 50265 reads in 10422 unique sequences.
    ## Sample 213 - 42230 reads in 9461 unique sequences.
    ## Sample 214 - 62067 reads in 18864 unique sequences.
    ## Sample 215 - 28910 reads in 5744 unique sequences.
    ## Sample 216 - 47666 reads in 12364 unique sequences.
    ## Sample 217 - 37803 reads in 9056 unique sequences.
    ## Sample 218 - 40337 reads in 8886 unique sequences.
    ## Sample 219 - 35858 reads in 8383 unique sequences.
    ## Sample 220 - 41493 reads in 9694 unique sequences.
    ## Sample 221 - 23791 reads in 6044 unique sequences.
    ## Sample 222 - 25314 reads in 6469 unique sequences.
    ## Sample 223 - 40659 reads in 5693 unique sequences.
    ## Sample 224 - 40313 reads in 7222 unique sequences.
    ## Sample 225 - 52209 reads in 9607 unique sequences.
    ## Sample 226 - 44096 reads in 11603 unique sequences.
    ## Sample 227 - 32828 reads in 5783 unique sequences.
    ## Sample 228 - 27820 reads in 4585 unique sequences.
    ## Sample 229 - 38727 reads in 5779 unique sequences.
    ## Sample 230 - 44708 reads in 7084 unique sequences.
    ## Sample 231 - 42876 reads in 10746 unique sequences.
    ## Sample 232 - 44529 reads in 10951 unique sequences.
    ## Sample 233 - 29068 reads in 5424 unique sequences.
    ## Sample 234 - 25991 reads in 5239 unique sequences.
    ## Sample 235 - 41986 reads in 9125 unique sequences.
    ## Sample 236 - 45244 reads in 9449 unique sequences.
    ## Sample 237 - 50284 reads in 12013 unique sequences.
    ## Sample 238 - 48420 reads in 11673 unique sequences.
    ## Sample 239 - 30974 reads in 7473 unique sequences.
    ## Sample 240 - 30442 reads in 7252 unique sequences.
    ## Sample 241 - 42401 reads in 7050 unique sequences.
    ## Sample 242 - 44036 reads in 7432 unique sequences.
    ## Sample 243 - 47187 reads in 8549 unique sequences.
    ## Sample 244 - 48617 reads in 11940 unique sequences.
    ## Sample 245 - 27303 reads in 5050 unique sequences.
    ## Sample 246 - 29614 reads in 6065 unique sequences.
    ## Sample 247 - 8065 reads in 2825 unique sequences.
    ## Sample 248 - 41224 reads in 8163 unique sequences.
    ## Sample 249 - 8030 reads in 2892 unique sequences.
    ## Sample 250 - 46405 reads in 10751 unique sequences.
    ## Sample 251 - 6679 reads in 2306 unique sequences.
    ## Sample 252 - 28656 reads in 6653 unique sequences.
    ## Sample 253 - 28934 reads in 8146 unique sequences.
    ## Sample 254 - 26179 reads in 8994 unique sequences.
    ## Sample 255 - 34044 reads in 9887 unique sequences.
    ## Sample 256 - 31535 reads in 11405 unique sequences.
    ## Sample 257 - 21912 reads in 6553 unique sequences.
    ## Sample 258 - 21620 reads in 7697 unique sequences.
    ## Sample 259 - 36042 reads in 15227 unique sequences.
    ## Sample 260 - 48251 reads in 22207 unique sequences.
    ## Sample 261 - 62368 reads in 26057 unique sequences.
    ## Sample 262 - 31508 reads in 12808 unique sequences.
    ## Sample 263 - 38809 reads in 17158 unique sequences.
    ## Sample 264 - 36789 reads in 15238 unique sequences.
    ## Sample 265 - 27951 reads in 9814 unique sequences.
    ## Sample 266 - 42029 reads in 18735 unique sequences.
    ## Sample 267 - 38002 reads in 17011 unique sequences.
    ## Sample 268 - 35075 reads in 14740 unique sequences.
    ## Sample 269 - 38989 reads in 17401 unique sequences.
    ## Sample 270 - 42147 reads in 15748 unique sequences.
    ## Sample 271 - 21383 reads in 7601 unique sequences.
    ## Sample 272 - 36223 reads in 16074 unique sequences.
    ## Sample 273 - 36957 reads in 15707 unique sequences.
    ## Sample 274 - 31767 reads in 12409 unique sequences.
    ## Sample 275 - 43283 reads in 19722 unique sequences.
    ## Sample 276 - 48074 reads in 21936 unique sequences.
    ## Sample 277 - 34770 reads in 13274 unique sequences.
    ## Sample 278 - 39876 reads in 17571 unique sequences.
    ## Sample 279 - 49759 reads in 20803 unique sequences.
    ## Sample 280 - 29085 reads in 12810 unique sequences.
    ## Sample 281 - 33915 reads in 16762 unique sequences.
    ## Sample 282 - 30444 reads in 13534 unique sequences.
    ## Sample 283 - 29579 reads in 11609 unique sequences.
    ## Sample 284 - 39777 reads in 17124 unique sequences.
    ## Sample 285 - 43819 reads in 18998 unique sequences.
    ## Sample 286 - 27809 reads in 10187 unique sequences.
    ## Sample 287 - 31896 reads in 11615 unique sequences.
    ## Sample 288 - 20516 reads in 7977 unique sequences.

``` r
# reverses
dadaRs <- dada(filtRs, err=errR, multithread=TRUE)
```

    ## Sample 1 - 42283 reads in 6417 unique sequences.
    ## Sample 2 - 38864 reads in 6837 unique sequences.
    ## Sample 3 - 41611 reads in 13271 unique sequences.
    ## Sample 4 - 47820 reads in 15365 unique sequences.
    ## Sample 5 - 28589 reads in 5782 unique sequences.
    ## Sample 6 - 33993 reads in 8387 unique sequences.
    ## Sample 7 - 42594 reads in 6018 unique sequences.
    ## Sample 8 - 43747 reads in 6822 unique sequences.
    ## Sample 9 - 44491 reads in 16050 unique sequences.
    ## Sample 10 - 47256 reads in 12499 unique sequences.
    ## Sample 11 - 26021 reads in 6442 unique sequences.
    ## Sample 12 - 32577 reads in 5676 unique sequences.
    ## Sample 13 - 41045 reads in 8177 unique sequences.
    ## Sample 14 - 53656 reads in 9400 unique sequences.
    ## Sample 15 - 43154 reads in 19197 unique sequences.
    ## Sample 16 - 61232 reads in 18170 unique sequences.
    ## Sample 17 - 27351 reads in 5780 unique sequences.
    ## Sample 18 - 41703 reads in 9215 unique sequences.
    ## Sample 19 - 45761 reads in 7016 unique sequences.
    ## Sample 20 - 56937 reads in 8619 unique sequences.
    ## Sample 21 - 46638 reads in 7977 unique sequences.
    ## Sample 22 - 60252 reads in 9638 unique sequences.
    ## Sample 23 - 30115 reads in 5226 unique sequences.
    ## Sample 24 - 38326 reads in 6356 unique sequences.
    ## Sample 25 - 39466 reads in 9136 unique sequences.
    ## Sample 26 - 50540 reads in 12057 unique sequences.
    ## Sample 27 - 44184 reads in 11347 unique sequences.
    ## Sample 28 - 56243 reads in 14729 unique sequences.
    ## Sample 29 - 29354 reads in 7059 unique sequences.
    ## Sample 30 - 36805 reads in 9117 unique sequences.
    ## Sample 31 - 42209 reads in 7894 unique sequences.
    ## Sample 32 - 43837 reads in 9286 unique sequences.
    ## Sample 33 - 44311 reads in 10460 unique sequences.
    ## Sample 34 - 49578 reads in 14791 unique sequences.
    ## Sample 35 - 23779 reads in 4958 unique sequences.
    ## Sample 36 - 31487 reads in 6533 unique sequences.
    ## Sample 37 - 45261 reads in 8653 unique sequences.
    ## Sample 38 - 42546 reads in 7341 unique sequences.
    ## Sample 39 - 45476 reads in 10320 unique sequences.
    ## Sample 40 - 44676 reads in 8089 unique sequences.
    ## Sample 41 - 26218 reads in 5492 unique sequences.
    ## Sample 42 - 27470 reads in 5033 unique sequences.
    ## Sample 43 - 40008 reads in 8301 unique sequences.
    ## Sample 44 - 45000 reads in 9028 unique sequences.
    ## Sample 45 - 39520 reads in 19283 unique sequences.
    ## Sample 46 - 46067 reads in 15885 unique sequences.
    ## Sample 47 - 23410 reads in 6242 unique sequences.
    ## Sample 48 - 34185 reads in 7711 unique sequences.
    ## Sample 49 - 40593 reads in 5598 unique sequences.
    ## Sample 50 - 38887 reads in 5663 unique sequences.
    ## Sample 51 - 43250 reads in 6886 unique sequences.
    ## Sample 52 - 54675 reads in 9241 unique sequences.
    ## Sample 53 - 28355 reads in 4512 unique sequences.
    ## Sample 54 - 31266 reads in 5212 unique sequences.
    ## Sample 55 - 43408 reads in 8480 unique sequences.
    ## Sample 56 - 40281 reads in 7873 unique sequences.
    ## Sample 57 - 48150 reads in 13684 unique sequences.
    ## Sample 58 - 43145 reads in 12747 unique sequences.
    ## Sample 59 - 28113 reads in 6247 unique sequences.
    ## Sample 60 - 27064 reads in 5878 unique sequences.
    ## Sample 61 - 55548 reads in 8298 unique sequences.
    ## Sample 62 - 41689 reads in 8397 unique sequences.
    ## Sample 63 - 64153 reads in 13001 unique sequences.
    ## Sample 64 - 47165 reads in 12644 unique sequences.
    ## Sample 65 - 39147 reads in 6435 unique sequences.
    ## Sample 66 - 25907 reads in 6092 unique sequences.
    ## Sample 67 - 62953 reads in 7141 unique sequences.
    ## Sample 68 - 47134 reads in 5713 unique sequences.
    ## Sample 69 - 59104 reads in 14345 unique sequences.
    ## Sample 70 - 48227 reads in 9576 unique sequences.
    ## Sample 71 - 34226 reads in 4619 unique sequences.
    ## Sample 72 - 31870 reads in 4162 unique sequences.
    ## Sample 73 - 56913 reads in 8609 unique sequences.
    ## Sample 74 - 55501 reads in 6645 unique sequences.
    ## Sample 75 - 60451 reads in 10878 unique sequences.
    ## Sample 76 - 62258 reads in 8570 unique sequences.
    ## Sample 77 - 35812 reads in 5892 unique sequences.
    ## Sample 78 - 40494 reads in 5387 unique sequences.
    ## Sample 79 - 51471 reads in 7082 unique sequences.
    ## Sample 80 - 55024 reads in 8885 unique sequences.
    ## Sample 81 - 51867 reads in 13799 unique sequences.
    ## Sample 82 - 54432 reads in 18623 unique sequences.
    ## Sample 83 - 33534 reads in 5495 unique sequences.
    ## Sample 84 - 34095 reads in 7002 unique sequences.
    ## Sample 85 - 24142 reads in 3369 unique sequences.
    ## Sample 86 - 44285 reads in 5332 unique sequences.
    ## Sample 87 - 21019 reads in 4258 unique sequences.
    ## Sample 88 - 39659 reads in 7539 unique sequences.
    ## Sample 89 - 12116 reads in 2205 unique sequences.
    ## Sample 90 - 25413 reads in 3809 unique sequences.
    ## Sample 91 - 37270 reads in 4872 unique sequences.
    ## Sample 92 - 39941 reads in 5515 unique sequences.
    ## Sample 93 - 37933 reads in 8014 unique sequences.
    ## Sample 94 - 48208 reads in 9441 unique sequences.
    ## Sample 95 - 24194 reads in 3861 unique sequences.
    ## Sample 96 - 31501 reads in 4754 unique sequences.
    ## Sample 97 - 48703 reads in 5769 unique sequences.
    ## Sample 98 - 44929 reads in 5488 unique sequences.
    ## Sample 99 - 47269 reads in 7943 unique sequences.
    ## Sample 100 - 52355 reads in 11198 unique sequences.
    ## Sample 101 - 29740 reads in 4407 unique sequences.
    ## Sample 102 - 35082 reads in 4423 unique sequences.
    ## Sample 103 - 44813 reads in 5193 unique sequences.
    ## Sample 104 - 36850 reads in 7051 unique sequences.
    ## Sample 105 - 43122 reads in 10558 unique sequences.
    ## Sample 106 - 39451 reads in 12342 unique sequences.
    ## Sample 107 - 26387 reads in 3837 unique sequences.
    ## Sample 108 - 26515 reads in 5924 unique sequences.
    ## Sample 109 - 46629 reads in 9918 unique sequences.
    ## Sample 110 - 46091 reads in 9920 unique sequences.
    ## Sample 111 - 51552 reads in 16917 unique sequences.
    ## Sample 112 - 52214 reads in 18000 unique sequences.
    ## Sample 113 - 29393 reads in 7332 unique sequences.
    ## Sample 114 - 33381 reads in 8585 unique sequences.
    ## Sample 115 - 59705 reads in 11116 unique sequences.
    ## Sample 116 - 42974 reads in 13188 unique sequences.
    ## Sample 117 - 52812 reads in 19930 unique sequences.
    ## Sample 118 - 40215 reads in 21565 unique sequences.
    ## Sample 119 - 32228 reads in 8092 unique sequences.
    ## Sample 120 - 28894 reads in 11907 unique sequences.
    ## Sample 121 - 39503 reads in 9160 unique sequences.
    ## Sample 122 - 38339 reads in 6789 unique sequences.
    ## Sample 123 - 42892 reads in 11092 unique sequences.
    ## Sample 124 - 44229 reads in 10136 unique sequences.
    ## Sample 125 - 26386 reads in 6376 unique sequences.
    ## Sample 126 - 28505 reads in 5160 unique sequences.
    ## Sample 127 - 53488 reads in 12763 unique sequences.
    ## Sample 128 - 42712 reads in 8659 unique sequences.
    ## Sample 129 - 53424 reads in 16035 unique sequences.
    ## Sample 130 - 43180 reads in 14128 unique sequences.
    ## Sample 131 - 31575 reads in 7900 unique sequences.
    ## Sample 132 - 29468 reads in 6727 unique sequences.
    ## Sample 133 - 39556 reads in 6965 unique sequences.
    ## Sample 134 - 40183 reads in 7326 unique sequences.
    ## Sample 135 - 49106 reads in 8730 unique sequences.
    ## Sample 136 - 49285 reads in 13330 unique sequences.
    ## Sample 137 - 29595 reads in 5541 unique sequences.
    ## Sample 138 - 30951 reads in 6276 unique sequences.
    ## Sample 139 - 39646 reads in 8044 unique sequences.
    ## Sample 140 - 40876 reads in 8658 unique sequences.
    ## Sample 141 - 44830 reads in 9840 unique sequences.
    ## Sample 142 - 49065 reads in 15487 unique sequences.
    ## Sample 143 - 28013 reads in 5916 unique sequences.
    ## Sample 144 - 33906 reads in 7511 unique sequences.
    ## Sample 145 - 42523 reads in 12128 unique sequences.
    ## Sample 146 - 46555 reads in 12686 unique sequences.
    ## Sample 147 - 42619 reads in 15736 unique sequences.
    ## Sample 148 - 51061 reads in 17266 unique sequences.
    ## Sample 149 - 26876 reads in 8116 unique sequences.
    ## Sample 150 - 34499 reads in 10045 unique sequences.
    ## Sample 151 - 46215 reads in 6503 unique sequences.
    ## Sample 152 - 44426 reads in 6218 unique sequences.
    ## Sample 153 - 48736 reads in 8949 unique sequences.
    ## Sample 154 - 46469 reads in 10486 unique sequences.
    ## Sample 155 - 29016 reads in 4894 unique sequences.
    ## Sample 156 - 27185 reads in 4549 unique sequences.
    ## Sample 157 - 46721 reads in 10495 unique sequences.
    ## Sample 158 - 46190 reads in 10200 unique sequences.
    ## Sample 159 - 51493 reads in 14748 unique sequences.
    ## Sample 160 - 55195 reads in 15786 unique sequences.
    ## Sample 161 - 29959 reads in 7361 unique sequences.
    ## Sample 162 - 33018 reads in 7732 unique sequences.
    ## Sample 163 - 53589 reads in 8257 unique sequences.
    ## Sample 164 - 45196 reads in 6346 unique sequences.
    ## Sample 165 - 57494 reads in 21875 unique sequences.
    ## Sample 166 - 52725 reads in 15855 unique sequences.
    ## Sample 167 - 36310 reads in 8244 unique sequences.
    ## Sample 168 - 30039 reads in 5655 unique sequences.
    ## Sample 169 - 59510 reads in 6967 unique sequences.
    ## Sample 170 - 47431 reads in 5840 unique sequences.
    ## Sample 171 - 53408 reads in 11536 unique sequences.
    ## Sample 172 - 48421 reads in 9040 unique sequences.
    ## Sample 173 - 36597 reads in 4702 unique sequences.
    ## Sample 174 - 27107 reads in 4031 unique sequences.
    ## Sample 175 - 38469 reads in 11489 unique sequences.
    ## Sample 176 - 42908 reads in 11704 unique sequences.
    ## Sample 177 - 39215 reads in 14659 unique sequences.
    ## Sample 178 - 44368 reads in 15761 unique sequences.
    ## Sample 179 - 23710 reads in 7402 unique sequences.
    ## Sample 180 - 24740 reads in 6895 unique sequences.
    ## Sample 181 - 29076 reads in 4756 unique sequences.
    ## Sample 182 - 36983 reads in 7619 unique sequences.
    ## Sample 183 - 32950 reads in 10016 unique sequences.
    ## Sample 184 - 44789 reads in 17532 unique sequences.
    ## Sample 185 - 24596 reads in 4448 unique sequences.
    ## Sample 186 - 29983 reads in 6344 unique sequences.
    ## Sample 187 - 53739 reads in 6552 unique sequences.
    ## Sample 188 - 38569 reads in 6100 unique sequences.
    ## Sample 189 - 52872 reads in 23737 unique sequences.
    ## Sample 190 - 39740 reads in 14233 unique sequences.
    ## Sample 191 - 40477 reads in 11193 unique sequences.
    ## Sample 192 - 24851 reads in 4499 unique sequences.
    ## Sample 193 - 38565 reads in 6172 unique sequences.
    ## Sample 194 - 50895 reads in 8428 unique sequences.
    ## Sample 195 - 41992 reads in 7569 unique sequences.
    ## Sample 196 - 57093 reads in 12783 unique sequences.
    ## Sample 197 - 23472 reads in 4232 unique sequences.
    ## Sample 198 - 37130 reads in 7230 unique sequences.
    ## Sample 199 - 54453 reads in 11087 unique sequences.
    ## Sample 200 - 50438 reads in 8967 unique sequences.
    ## Sample 201 - 61494 reads in 26320 unique sequences.
    ## Sample 202 - 59792 reads in 28957 unique sequences.
    ## Sample 203 - 44932 reads in 12042 unique sequences.
    ## Sample 204 - 45384 reads in 16115 unique sequences.
    ## Sample 205 - 48444 reads in 11283 unique sequences.
    ## Sample 206 - 47348 reads in 10152 unique sequences.
    ## Sample 207 - 50217 reads in 15638 unique sequences.
    ## Sample 208 - 59579 reads in 19044 unique sequences.
    ## Sample 209 - 35088 reads in 8229 unique sequences.
    ## Sample 210 - 38824 reads in 8754 unique sequences.
    ## Sample 211 - 41327 reads in 9110 unique sequences.
    ## Sample 212 - 50265 reads in 12520 unique sequences.
    ## Sample 213 - 42230 reads in 11196 unique sequences.
    ## Sample 214 - 62067 reads in 31401 unique sequences.
    ## Sample 215 - 28910 reads in 6388 unique sequences.
    ## Sample 216 - 47666 reads in 17814 unique sequences.
    ## Sample 217 - 37803 reads in 7149 unique sequences.
    ## Sample 218 - 40337 reads in 7038 unique sequences.
    ## Sample 219 - 35858 reads in 7095 unique sequences.
    ## Sample 220 - 41493 reads in 8169 unique sequences.
    ## Sample 221 - 23791 reads in 4768 unique sequences.
    ## Sample 222 - 25314 reads in 4937 unique sequences.
    ## Sample 223 - 40659 reads in 5215 unique sequences.
    ## Sample 224 - 40313 reads in 8557 unique sequences.
    ## Sample 225 - 52209 reads in 10902 unique sequences.
    ## Sample 226 - 44096 reads in 17100 unique sequences.
    ## Sample 227 - 32828 reads in 5752 unique sequences.
    ## Sample 228 - 27820 reads in 3932 unique sequences.
    ## Sample 229 - 38727 reads in 5009 unique sequences.
    ## Sample 230 - 44708 reads in 6192 unique sequences.
    ## Sample 231 - 42876 reads in 12708 unique sequences.
    ## Sample 232 - 44529 reads in 13784 unique sequences.
    ## Sample 233 - 29068 reads in 5003 unique sequences.
    ## Sample 234 - 25991 reads in 4850 unique sequences.
    ## Sample 235 - 41986 reads in 8222 unique sequences.
    ## Sample 236 - 45244 reads in 8388 unique sequences.
    ## Sample 237 - 50284 reads in 12813 unique sequences.
    ## Sample 238 - 48420 reads in 12227 unique sequences.
    ## Sample 239 - 30974 reads in 6577 unique sequences.
    ## Sample 240 - 30442 reads in 6427 unique sequences.
    ## Sample 241 - 42401 reads in 5903 unique sequences.
    ## Sample 242 - 44036 reads in 6616 unique sequences.
    ## Sample 243 - 47187 reads in 8495 unique sequences.
    ## Sample 244 - 48617 reads in 16872 unique sequences.
    ## Sample 245 - 27303 reads in 4155 unique sequences.
    ## Sample 246 - 29614 reads in 5765 unique sequences.
    ## Sample 247 - 8065 reads in 1901 unique sequences.
    ## Sample 248 - 41224 reads in 6672 unique sequences.
    ## Sample 249 - 8030 reads in 2181 unique sequences.
    ## Sample 250 - 46405 reads in 11611 unique sequences.
    ## Sample 251 - 6679 reads in 1581 unique sequences.
    ## Sample 252 - 28656 reads in 5313 unique sequences.
    ## Sample 253 - 28934 reads in 6097 unique sequences.
    ## Sample 254 - 26179 reads in 8381 unique sequences.
    ## Sample 255 - 34044 reads in 8765 unique sequences.
    ## Sample 256 - 31535 reads in 11934 unique sequences.
    ## Sample 257 - 21912 reads in 4800 unique sequences.
    ## Sample 258 - 21620 reads in 6936 unique sequences.
    ## Sample 259 - 36042 reads in 31889 unique sequences.
    ## Sample 260 - 48251 reads in 37234 unique sequences.
    ## Sample 261 - 62368 reads in 43038 unique sequences.
    ## Sample 262 - 31508 reads in 17428 unique sequences.
    ## Sample 263 - 38809 reads in 23247 unique sequences.
    ## Sample 264 - 36789 reads in 24259 unique sequences.
    ## Sample 265 - 27951 reads in 27335 unique sequences.
    ## Sample 266 - 42029 reads in 35078 unique sequences.
    ## Sample 267 - 38002 reads in 36757 unique sequences.
    ## Sample 268 - 35075 reads in 18498 unique sequences.
    ## Sample 269 - 38989 reads in 20197 unique sequences.
    ## Sample 270 - 42147 reads in 21691 unique sequences.
    ## Sample 271 - 21383 reads in 6984 unique sequences.
    ## Sample 272 - 36223 reads in 21059 unique sequences.
    ## Sample 273 - 36957 reads in 22278 unique sequences.
    ## Sample 274 - 31767 reads in 20492 unique sequences.
    ## Sample 275 - 43283 reads in 35459 unique sequences.
    ## Sample 276 - 48074 reads in 43773 unique sequences.
    ## Sample 277 - 34770 reads in 17044 unique sequences.
    ## Sample 278 - 39876 reads in 22512 unique sequences.
    ## Sample 279 - 49759 reads in 26778 unique sequences.
    ## Sample 280 - 29085 reads in 26566 unique sequences.
    ## Sample 281 - 33915 reads in 27042 unique sequences.
    ## Sample 282 - 30444 reads in 22599 unique sequences.
    ## Sample 283 - 29579 reads in 13311 unique sequences.
    ## Sample 284 - 39777 reads in 21372 unique sequences.
    ## Sample 285 - 43819 reads in 24436 unique sequences.
    ## Sample 286 - 27809 reads in 9076 unique sequences.
    ## Sample 287 - 31896 reads in 10600 unique sequences.
    ## Sample 288 - 20516 reads in 7019 unique sequences.

Merge paired end reads

``` r
# too many reads are getting filtered out during the merge step!
mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs, verbose=TRUE,
                      minOverlap = 10,
                      maxMismatch = 0) # adding parameters to see if that helps...
```

    ## 41351 paired-reads (in 11 unique pairings) successfully merged out of 41614 (in 32 pairings) input.

    ## 36137 paired-reads (in 10 unique pairings) successfully merged out of 37958 (in 33 pairings) input.

    ## 32800 paired-reads (in 29 unique pairings) successfully merged out of 38855 (in 77 pairings) input.

    ## 36985 paired-reads (in 46 unique pairings) successfully merged out of 45036 (in 141 pairings) input.

    ## 26903 paired-reads (in 10 unique pairings) successfully merged out of 27775 (in 27 pairings) input.

    ## 29182 paired-reads (in 15 unique pairings) successfully merged out of 32349 (in 39 pairings) input.

    ## 41761 paired-reads (in 10 unique pairings) successfully merged out of 42082 (in 37 pairings) input.

    ## 41267 paired-reads (in 12 unique pairings) successfully merged out of 43114 (in 51 pairings) input.

    ## 33500 paired-reads (in 40 unique pairings) successfully merged out of 41511 (in 141 pairings) input.

    ## 39178 paired-reads (in 57 unique pairings) successfully merged out of 45058 (in 139 pairings) input.

    ## 22888 paired-reads (in 8 unique pairings) successfully merged out of 25081 (in 29 pairings) input.

    ## 30554 paired-reads (in 15 unique pairings) successfully merged out of 31839 (in 52 pairings) input.

    ## 38333 paired-reads (in 12 unique pairings) successfully merged out of 38938 (in 44 pairings) input.

    ## 50320 paired-reads (in 23 unique pairings) successfully merged out of 52460 (in 66 pairings) input.

    ## 29314 paired-reads (in 55 unique pairings) successfully merged out of 38138 (in 154 pairings) input.

    ## 45296 paired-reads (in 54 unique pairings) successfully merged out of 57646 (in 183 pairings) input.

    ## 25550 paired-reads (in 9 unique pairings) successfully merged out of 25917 (in 38 pairings) input.

    ## 36857 paired-reads (in 17 unique pairings) successfully merged out of 40097 (in 54 pairings) input.

    ## 44780 paired-reads (in 16 unique pairings) successfully merged out of 45173 (in 40 pairings) input.

    ## 55798 paired-reads (in 14 unique pairings) successfully merged out of 56241 (in 36 pairings) input.

    ## 44757 paired-reads (in 30 unique pairings) successfully merged out of 45857 (in 69 pairings) input.

    ## 58327 paired-reads (in 27 unique pairings) successfully merged out of 59433 (in 70 pairings) input.

    ## 29329 paired-reads (in 11 unique pairings) successfully merged out of 29635 (in 31 pairings) input.

    ## 37365 paired-reads (in 16 unique pairings) successfully merged out of 37764 (in 33 pairings) input.

    ## 37788 paired-reads (in 44 unique pairings) successfully merged out of 38803 (in 72 pairings) input.

    ## 48066 paired-reads (in 57 unique pairings) successfully merged out of 49436 (in 97 pairings) input.

    ## 39700 paired-reads (in 52 unique pairings) successfully merged out of 41323 (in 106 pairings) input.

    ## 50329 paired-reads (in 59 unique pairings) successfully merged out of 54008 (in 140 pairings) input.

    ## 28078 paired-reads (in 33 unique pairings) successfully merged out of 28661 (in 59 pairings) input.

    ## 34733 paired-reads (in 31 unique pairings) successfully merged out of 35624 (in 55 pairings) input.

    ## 40577 paired-reads (in 19 unique pairings) successfully merged out of 41313 (in 46 pairings) input.

    ## 41147 paired-reads (in 32 unique pairings) successfully merged out of 42604 (in 76 pairings) input.

    ## 39856 paired-reads (in 36 unique pairings) successfully merged out of 42731 (in 87 pairings) input.

    ## 40939 paired-reads (in 52 unique pairings) successfully merged out of 46773 (in 122 pairings) input.

    ## 22689 paired-reads (in 14 unique pairings) successfully merged out of 23130 (in 33 pairings) input.

    ## 30076 paired-reads (in 21 unique pairings) successfully merged out of 30677 (in 55 pairings) input.

    ## 41250 paired-reads (in 27 unique pairings) successfully merged out of 42206 (in 58 pairings) input.

    ## 40819 paired-reads (in 26 unique pairings) successfully merged out of 41898 (in 46 pairings) input.

    ## 40912 paired-reads (in 39 unique pairings) successfully merged out of 44183 (in 87 pairings) input.

    ## 42522 paired-reads (in 35 unique pairings) successfully merged out of 43871 (in 74 pairings) input.

    ## 24762 paired-reads (in 15 unique pairings) successfully merged out of 25642 (in 31 pairings) input.

    ## 26725 paired-reads (in 18 unique pairings) successfully merged out of 27047 (in 38 pairings) input.

    ## 38332 paired-reads (in 37 unique pairings) successfully merged out of 39160 (in 94 pairings) input.

    ## 41078 paired-reads (in 27 unique pairings) successfully merged out of 43646 (in 63 pairings) input.

    ## 22842 paired-reads (in 48 unique pairings) successfully merged out of 35660 (in 206 pairings) input.

    ## 27940 paired-reads (in 60 unique pairings) successfully merged out of 42252 (in 212 pairings) input.

    ## 21211 paired-reads (in 15 unique pairings) successfully merged out of 22425 (in 66 pairings) input.

    ## 29977 paired-reads (in 17 unique pairings) successfully merged out of 32935 (in 71 pairings) input.

    ## 40008 paired-reads (in 9 unique pairings) successfully merged out of 40220 (in 24 pairings) input.

    ## 38188 paired-reads (in 11 unique pairings) successfully merged out of 38456 (in 33 pairings) input.

    ## 41680 paired-reads (in 21 unique pairings) successfully merged out of 42546 (in 54 pairings) input.

    ## 52190 paired-reads (in 32 unique pairings) successfully merged out of 53731 (in 81 pairings) input.

    ## 27764 paired-reads (in 10 unique pairings) successfully merged out of 27949 (in 31 pairings) input.

    ## 30458 paired-reads (in 17 unique pairings) successfully merged out of 30694 (in 36 pairings) input.

    ## 41506 paired-reads (in 30 unique pairings) successfully merged out of 42270 (in 63 pairings) input.

    ## 38553 paired-reads (in 25 unique pairings) successfully merged out of 39397 (in 56 pairings) input.

    ## 39037 paired-reads (in 49 unique pairings) successfully merged out of 45711 (in 136 pairings) input.

    ## 35774 paired-reads (in 46 unique pairings) successfully merged out of 41014 (in 136 pairings) input.

    ## 26499 paired-reads (in 29 unique pairings) successfully merged out of 27330 (in 56 pairings) input.

    ## 25688 paired-reads (in 18 unique pairings) successfully merged out of 26376 (in 59 pairings) input.

    ## 54372 paired-reads (in 14 unique pairings) successfully merged out of 54756 (in 35 pairings) input.

    ## 40047 paired-reads (in 14 unique pairings) successfully merged out of 40689 (in 34 pairings) input.

    ## 58543 paired-reads (in 41 unique pairings) successfully merged out of 62063 (in 104 pairings) input.

    ## 41491 paired-reads (in 35 unique pairings) successfully merged out of 45262 (in 103 pairings) input.

    ## 37968 paired-reads (in 10 unique pairings) successfully merged out of 38303 (in 29 pairings) input.

    ## 24433 paired-reads (in 13 unique pairings) successfully merged out of 25103 (in 37 pairings) input.

    ## 62134 paired-reads (in 5 unique pairings) successfully merged out of 62261 (in 19 pairings) input.

    ## 46260 paired-reads (in 6 unique pairings) successfully merged out of 46413 (in 22 pairings) input.

    ## 50501 paired-reads (in 37 unique pairings) successfully merged out of 51228 (in 99 pairings) input.

    ## 43663 paired-reads (in 27 unique pairings) successfully merged out of 46652 (in 73 pairings) input.

    ## 33297 paired-reads (in 6 unique pairings) successfully merged out of 33536 (in 27 pairings) input.

    ## 31321 paired-reads (in 6 unique pairings) successfully merged out of 31430 (in 24 pairings) input.

    ## 55295 paired-reads (in 18 unique pairings) successfully merged out of 55912 (in 42 pairings) input.

    ## 55114 paired-reads (in 6 unique pairings) successfully merged out of 55226 (in 20 pairings) input.

    ## 56415 paired-reads (in 23 unique pairings) successfully merged out of 58657 (in 72 pairings) input.

    ## 60878 paired-reads (in 13 unique pairings) successfully merged out of 61705 (in 43 pairings) input.

    ## 34722 paired-reads (in 16 unique pairings) successfully merged out of 34987 (in 32 pairings) input.

    ## 40058 paired-reads (in 9 unique pairings) successfully merged out of 40171 (in 24 pairings) input.

    ## 49986 paired-reads (in 6 unique pairings) successfully merged out of 50934 (in 27 pairings) input.

    ## 52545 paired-reads (in 19 unique pairings) successfully merged out of 54336 (in 61 pairings) input.

    ## 41293 paired-reads (in 48 unique pairings) successfully merged out of 49390 (in 133 pairings) input.

    ## 40572 paired-reads (in 47 unique pairings) successfully merged out of 51081 (in 147 pairings) input.

    ## 31317 paired-reads (in 8 unique pairings) successfully merged out of 32968 (in 24 pairings) input.

    ## 31297 paired-reads (in 13 unique pairings) successfully merged out of 33168 (in 45 pairings) input.

    ## 22108 paired-reads (in 9 unique pairings) successfully merged out of 23880 (in 26 pairings) input.

    ## 41435 paired-reads (in 6 unique pairings) successfully merged out of 44022 (in 21 pairings) input.

    ## 17576 paired-reads (in 16 unique pairings) successfully merged out of 20315 (in 60 pairings) input.

    ## 36267 paired-reads (in 21 unique pairings) successfully merged out of 38681 (in 67 pairings) input.

    ## 10635 paired-reads (in 6 unique pairings) successfully merged out of 11865 (in 25 pairings) input.

    ## 23656 paired-reads (in 4 unique pairings) successfully merged out of 24057 (in 19 pairings) input.

    ## 36677 paired-reads (in 7 unique pairings) successfully merged out of 36923 (in 20 pairings) input.

    ## 39334 paired-reads (in 9 unique pairings) successfully merged out of 39496 (in 25 pairings) input.

    ## 33902 paired-reads (in 37 unique pairings) successfully merged out of 36938 (in 91 pairings) input.

    ## 44556 paired-reads (in 22 unique pairings) successfully merged out of 44933 (in 74 pairings) input.

    ## 23504 paired-reads (in 10 unique pairings) successfully merged out of 23865 (in 22 pairings) input.

    ## 31033 paired-reads (in 9 unique pairings) successfully merged out of 31144 (in 23 pairings) input.

    ## 48066 paired-reads (in 8 unique pairings) successfully merged out of 48467 (in 27 pairings) input.

    ## 44389 paired-reads (in 7 unique pairings) successfully merged out of 44699 (in 24 pairings) input.

    ## 43375 paired-reads (in 31 unique pairings) successfully merged out of 46277 (in 108 pairings) input.

    ## 45162 paired-reads (in 37 unique pairings) successfully merged out of 50605 (in 92 pairings) input.

    ## 28816 paired-reads (in 8 unique pairings) successfully merged out of 29434 (in 30 pairings) input.

    ## 34761 paired-reads (in 11 unique pairings) successfully merged out of 34846 (in 28 pairings) input.

    ## 44591 paired-reads (in 4 unique pairings) successfully merged out of 44647 (in 13 pairings) input.

    ## 35536 paired-reads (in 17 unique pairings) successfully merged out of 36140 (in 36 pairings) input.

    ## 37065 paired-reads (in 29 unique pairings) successfully merged out of 41435 (in 96 pairings) input.

    ## 32100 paired-reads (in 35 unique pairings) successfully merged out of 37357 (in 102 pairings) input.

    ## 25663 paired-reads (in 6 unique pairings) successfully merged out of 26097 (in 17 pairings) input.

    ## 24791 paired-reads (in 10 unique pairings) successfully merged out of 25704 (in 27 pairings) input.

    ## 44452 paired-reads (in 54 unique pairings) successfully merged out of 45199 (in 100 pairings) input.

    ## 43211 paired-reads (in 40 unique pairings) successfully merged out of 44841 (in 85 pairings) input.

    ## 41881 paired-reads (in 53 unique pairings) successfully merged out of 48194 (in 153 pairings) input.

    ## 41083 paired-reads (in 52 unique pairings) successfully merged out of 48889 (in 151 pairings) input.

    ## 27206 paired-reads (in 43 unique pairings) successfully merged out of 28304 (in 95 pairings) input.

    ## 29960 paired-reads (in 27 unique pairings) successfully merged out of 32037 (in 68 pairings) input.

    ## 53707 paired-reads (in 18 unique pairings) successfully merged out of 56133 (in 86 pairings) input.

    ## 38927 paired-reads (in 9 unique pairings) successfully merged out of 41086 (in 55 pairings) input.

    ## 37316 paired-reads (in 70 unique pairings) successfully merged out of 47979 (in 231 pairings) input.

    ## 25565 paired-reads (in 28 unique pairings) successfully merged out of 29245 (in 150 pairings) input.

    ## 27417 paired-reads (in 11 unique pairings) successfully merged out of 28700 (in 70 pairings) input.

    ## 23699 paired-reads (in 12 unique pairings) successfully merged out of 25787 (in 70 pairings) input.

    ## 38329 paired-reads (in 23 unique pairings) successfully merged out of 38708 (in 40 pairings) input.

    ## 36688 paired-reads (in 18 unique pairings) successfully merged out of 37376 (in 42 pairings) input.

    ## 40161 paired-reads (in 39 unique pairings) successfully merged out of 40637 (in 79 pairings) input.

    ## 39655 paired-reads (in 25 unique pairings) successfully merged out of 42166 (in 66 pairings) input.

    ## 25501 paired-reads (in 22 unique pairings) successfully merged out of 25649 (in 35 pairings) input.

    ## 27279 paired-reads (in 16 unique pairings) successfully merged out of 27655 (in 36 pairings) input.

    ## 51630 paired-reads (in 57 unique pairings) successfully merged out of 52072 (in 86 pairings) input.

    ## 40734 paired-reads (in 19 unique pairings) successfully merged out of 41660 (in 41 pairings) input.

    ## 45720 paired-reads (in 67 unique pairings) successfully merged out of 47075 (in 169 pairings) input.

    ## 33593 paired-reads (in 56 unique pairings) successfully merged out of 40742 (in 140 pairings) input.

    ## 28608 paired-reads (in 35 unique pairings) successfully merged out of 30205 (in 72 pairings) input.

    ## 27188 paired-reads (in 15 unique pairings) successfully merged out of 28498 (in 52 pairings) input.

    ## 38404 paired-reads (in 34 unique pairings) successfully merged out of 38826 (in 73 pairings) input.

    ## 38468 paired-reads (in 12 unique pairings) successfully merged out of 39333 (in 31 pairings) input.

    ## 46180 paired-reads (in 39 unique pairings) successfully merged out of 46713 (in 95 pairings) input.

    ## 42207 paired-reads (in 34 unique pairings) successfully merged out of 46981 (in 93 pairings) input.

    ## 28573 paired-reads (in 27 unique pairings) successfully merged out of 28953 (in 63 pairings) input.

    ## 29227 paired-reads (in 18 unique pairings) successfully merged out of 30081 (in 40 pairings) input.

    ## 38196 paired-reads (in 12 unique pairings) successfully merged out of 38547 (in 31 pairings) input.

    ## 39059 paired-reads (in 21 unique pairings) successfully merged out of 39951 (in 52 pairings) input.

    ## 41245 paired-reads (in 31 unique pairings) successfully merged out of 42115 (in 93 pairings) input.

    ## 40250 paired-reads (in 41 unique pairings) successfully merged out of 45481 (in 121 pairings) input.

    ## 26841 paired-reads (in 15 unique pairings) successfully merged out of 27073 (in 39 pairings) input.

    ## 32309 paired-reads (in 18 unique pairings) successfully merged out of 33026 (in 40 pairings) input.

    ## 37876 paired-reads (in 20 unique pairings) successfully merged out of 40250 (in 49 pairings) input.

    ## 42205 paired-reads (in 30 unique pairings) successfully merged out of 44756 (in 64 pairings) input.

    ## 33980 paired-reads (in 49 unique pairings) successfully merged out of 39178 (in 140 pairings) input.

    ## 41674 paired-reads (in 48 unique pairings) successfully merged out of 47732 (in 123 pairings) input.

    ## 23542 paired-reads (in 24 unique pairings) successfully merged out of 24863 (in 59 pairings) input.

    ## 30953 paired-reads (in 24 unique pairings) successfully merged out of 33005 (in 54 pairings) input.

    ## 45230 paired-reads (in 12 unique pairings) successfully merged out of 45798 (in 32 pairings) input.

    ## 43547 paired-reads (in 8 unique pairings) successfully merged out of 44013 (in 28 pairings) input.

    ## 44908 paired-reads (in 35 unique pairings) successfully merged out of 47646 (in 116 pairings) input.

    ## 41371 paired-reads (in 21 unique pairings) successfully merged out of 45081 (in 67 pairings) input.

    ## 27776 paired-reads (in 10 unique pairings) successfully merged out of 28563 (in 35 pairings) input.

    ## 26322 paired-reads (in 7 unique pairings) successfully merged out of 26787 (in 21 pairings) input.

    ## 44723 paired-reads (in 45 unique pairings) successfully merged out of 45323 (in 76 pairings) input.

    ## 43787 paired-reads (in 43 unique pairings) successfully merged out of 44690 (in 86 pairings) input.

    ## 44565 paired-reads (in 72 unique pairings) successfully merged out of 45580 (in 159 pairings) input.

    ## 47670 paired-reads (in 71 unique pairings) successfully merged out of 52337 (in 148 pairings) input.

    ## 27940 paired-reads (in 41 unique pairings) successfully merged out of 28569 (in 94 pairings) input.

    ## 30902 paired-reads (in 43 unique pairings) successfully merged out of 31490 (in 89 pairings) input.

    ## 52036 paired-reads (in 16 unique pairings) successfully merged out of 52704 (in 69 pairings) input.

    ## 44325 paired-reads (in 11 unique pairings) successfully merged out of 44639 (in 44 pairings) input.

    ## 41717 paired-reads (in 51 unique pairings) successfully merged out of 53187 (in 176 pairings) input.

    ## 42583 paired-reads (in 37 unique pairings) successfully merged out of 48786 (in 126 pairings) input.

    ## 32508 paired-reads (in 13 unique pairings) successfully merged out of 33216 (in 64 pairings) input.

    ## 28224 paired-reads (in 8 unique pairings) successfully merged out of 28475 (in 37 pairings) input.

    ## 58114 paired-reads (in 10 unique pairings) successfully merged out of 59098 (in 28 pairings) input.

    ## 47037 paired-reads (in 3 unique pairings) successfully merged out of 47118 (in 10 pairings) input.

    ## 46488 paired-reads (in 28 unique pairings) successfully merged out of 51578 (in 96 pairings) input.

    ## 45276 paired-reads (in 22 unique pairings) successfully merged out of 45584 (in 57 pairings) input.

    ## 35775 paired-reads (in 6 unique pairings) successfully merged out of 36257 (in 26 pairings) input.

    ## 26574 paired-reads (in 4 unique pairings) successfully merged out of 26640 (in 10 pairings) input.

    ## 35723 paired-reads (in 40 unique pairings) successfully merged out of 36820 (in 76 pairings) input.

    ## 39724 paired-reads (in 42 unique pairings) successfully merged out of 41274 (in 93 pairings) input.

    ## 30371 paired-reads (in 54 unique pairings) successfully merged out of 35845 (in 149 pairings) input.

    ## 33797 paired-reads (in 62 unique pairings) successfully merged out of 40927 (in 137 pairings) input.

    ## 21751 paired-reads (in 28 unique pairings) successfully merged out of 22561 (in 61 pairings) input.

    ## 23094 paired-reads (in 29 unique pairings) successfully merged out of 23754 (in 66 pairings) input.

    ## 28205 paired-reads (in 12 unique pairings) successfully merged out of 28639 (in 37 pairings) input.

    ## 34145 paired-reads (in 15 unique pairings) successfully merged out of 34551 (in 39 pairings) input.

    ## 25939 paired-reads (in 49 unique pairings) successfully merged out of 31089 (in 126 pairings) input.

    ## 32185 paired-reads (in 43 unique pairings) successfully merged out of 37091 (in 133 pairings) input.

    ## 23211 paired-reads (in 6 unique pairings) successfully merged out of 24036 (in 26 pairings) input.

    ## 27821 paired-reads (in 9 unique pairings) successfully merged out of 28135 (in 26 pairings) input.

    ## 52791 paired-reads (in 7 unique pairings) successfully merged out of 53439 (in 32 pairings) input.

    ## 36938 paired-reads (in 5 unique pairings) successfully merged out of 37228 (in 22 pairings) input.

    ## 33639 paired-reads (in 46 unique pairings) successfully merged out of 47089 (in 127 pairings) input.

    ## 30654 paired-reads (in 45 unique pairings) successfully merged out of 36049 (in 125 pairings) input.

    ## 33168 paired-reads (in 5 unique pairings) successfully merged out of 38288 (in 27 pairings) input.

    ## 23469 paired-reads (in 7 unique pairings) successfully merged out of 24313 (in 26 pairings) input.

    ## 37367 paired-reads (in 12 unique pairings) successfully merged out of 37939 (in 31 pairings) input.

    ## 49706 paired-reads (in 18 unique pairings) successfully merged out of 50322 (in 51 pairings) input.

    ## 39023 paired-reads (in 19 unique pairings) successfully merged out of 40953 (in 55 pairings) input.

    ## 51416 paired-reads (in 29 unique pairings) successfully merged out of 55317 (in 83 pairings) input.

    ## 22486 paired-reads (in 11 unique pairings) successfully merged out of 22961 (in 34 pairings) input.

    ## 35393 paired-reads (in 14 unique pairings) successfully merged out of 36318 (in 39 pairings) input.

    ## 48238 paired-reads (in 15 unique pairings) successfully merged out of 52936 (in 68 pairings) input.

    ## 47057 paired-reads (in 12 unique pairings) successfully merged out of 49554 (in 61 pairings) input.

    ## 42014 paired-reads (in 146 unique pairings) successfully merged out of 54813 (in 394 pairings) input.

    ## 36522 paired-reads (in 64 unique pairings) successfully merged out of 54226 (in 223 pairings) input.

    ## 36526 paired-reads (in 15 unique pairings) successfully merged out of 42950 (in 90 pairings) input.

    ## 32794 paired-reads (in 16 unique pairings) successfully merged out of 42798 (in 81 pairings) input.

    ## 45657 paired-reads (in 37 unique pairings) successfully merged out of 47031 (in 89 pairings) input.

    ## 44905 paired-reads (in 36 unique pairings) successfully merged out of 45870 (in 81 pairings) input.

    ## 41205 paired-reads (in 73 unique pairings) successfully merged out of 45359 (in 153 pairings) input.

    ## 49045 paired-reads (in 59 unique pairings) successfully merged out of 55096 (in 137 pairings) input.

    ## 33025 paired-reads (in 27 unique pairings) successfully merged out of 33913 (in 62 pairings) input.

    ## 36402 paired-reads (in 31 unique pairings) successfully merged out of 37246 (in 71 pairings) input.

    ## 38714 paired-reads (in 17 unique pairings) successfully merged out of 40478 (in 44 pairings) input.

    ## 47708 paired-reads (in 20 unique pairings) successfully merged out of 48494 (in 63 pairings) input.

    ## 36052 paired-reads (in 42 unique pairings) successfully merged out of 40702 (in 124 pairings) input.

    ## 39931 paired-reads (in 86 unique pairings) successfully merged out of 54249 (in 241 pairings) input.

    ## 27637 paired-reads (in 17 unique pairings) successfully merged out of 28400 (in 53 pairings) input.

    ## 37764 paired-reads (in 20 unique pairings) successfully merged out of 44275 (in 73 pairings) input.

    ## 35980 paired-reads (in 25 unique pairings) successfully merged out of 36959 (in 60 pairings) input.

    ## 38976 paired-reads (in 30 unique pairings) successfully merged out of 39594 (in 60 pairings) input.

    ## 33455 paired-reads (in 31 unique pairings) successfully merged out of 34873 (in 76 pairings) input.

    ## 38812 paired-reads (in 34 unique pairings) successfully merged out of 40439 (in 85 pairings) input.

    ## 22795 paired-reads (in 23 unique pairings) successfully merged out of 23163 (in 51 pairings) input.

    ## 24279 paired-reads (in 24 unique pairings) successfully merged out of 24717 (in 54 pairings) input.

    ## 39706 paired-reads (in 6 unique pairings) successfully merged out of 40391 (in 19 pairings) input.

    ## 35923 paired-reads (in 8 unique pairings) successfully merged out of 36111 (in 24 pairings) input.

    ## 46402 paired-reads (in 27 unique pairings) successfully merged out of 50707 (in 85 pairings) input.

    ## 31458 paired-reads (in 48 unique pairings) successfully merged out of 40758 (in 125 pairings) input.

    ## 30508 paired-reads (in 6 unique pairings) successfully merged out of 32174 (in 18 pairings) input.

    ## 27376 paired-reads (in 7 unique pairings) successfully merged out of 27460 (in 23 pairings) input.

    ## 36849 paired-reads (in 3 unique pairings) successfully merged out of 38280 (in 22 pairings) input.

    ## 43693 paired-reads (in 6 unique pairings) successfully merged out of 44321 (in 23 pairings) input.

    ## 29994 paired-reads (in 44 unique pairings) successfully merged out of 39580 (in 136 pairings) input.

    ## 35498 paired-reads (in 29 unique pairings) successfully merged out of 42064 (in 107 pairings) input.

    ## 26063 paired-reads (in 10 unique pairings) successfully merged out of 28341 (in 40 pairings) input.

    ## 24590 paired-reads (in 5 unique pairings) successfully merged out of 25488 (in 23 pairings) input.

    ## 40546 paired-reads (in 27 unique pairings) successfully merged out of 41096 (in 54 pairings) input.

    ## 43662 paired-reads (in 33 unique pairings) successfully merged out of 44388 (in 65 pairings) input.

    ## 44859 paired-reads (in 41 unique pairings) successfully merged out of 48388 (in 99 pairings) input.

    ## 42308 paired-reads (in 35 unique pairings) successfully merged out of 46446 (in 94 pairings) input.

    ## 29516 paired-reads (in 18 unique pairings) successfully merged out of 29936 (in 40 pairings) input.

    ## 28855 paired-reads (in 16 unique pairings) successfully merged out of 29568 (in 36 pairings) input.

    ## 41759 paired-reads (in 9 unique pairings) successfully merged out of 41942 (in 27 pairings) input.

    ## 42933 paired-reads (in 8 unique pairings) successfully merged out of 43217 (in 32 pairings) input.

    ## 44190 paired-reads (in 24 unique pairings) successfully merged out of 46277 (in 72 pairings) input.

    ## 37145 paired-reads (in 40 unique pairings) successfully merged out of 38060 (in 115 pairings) input.

    ## 26825 paired-reads (in 8 unique pairings) successfully merged out of 27003 (in 29 pairings) input.

    ## 27847 paired-reads (in 10 unique pairings) successfully merged out of 28183 (in 41 pairings) input.

    ## 7599 paired-reads (in 4 unique pairings) successfully merged out of 7741 (in 11 pairings) input.

    ## 39650 paired-reads (in 10 unique pairings) successfully merged out of 40374 (in 22 pairings) input.

    ## 7298 paired-reads (in 11 unique pairings) successfully merged out of 7438 (in 31 pairings) input.

    ## 40365 paired-reads (in 26 unique pairings) successfully merged out of 44475 (in 79 pairings) input.

    ## 6296 paired-reads (in 3 unique pairings) successfully merged out of 6381 (in 8 pairings) input.

    ## 27288 paired-reads (in 10 unique pairings) successfully merged out of 27912 (in 25 pairings) input.

    ## 28041 paired-reads (in 15 unique pairings) successfully merged out of 28464 (in 40 pairings) input.

    ## 24563 paired-reads (in 19 unique pairings) successfully merged out of 25313 (in 44 pairings) input.

    ## 30907 paired-reads (in 29 unique pairings) successfully merged out of 32694 (in 69 pairings) input.

    ## 25847 paired-reads (in 34 unique pairings) successfully merged out of 29126 (in 95 pairings) input.

    ## 21247 paired-reads (in 19 unique pairings) successfully merged out of 21417 (in 39 pairings) input.

    ## 20427 paired-reads (in 20 unique pairings) successfully merged out of 20811 (in 44 pairings) input.

    ## 730 paired-reads (in 4 unique pairings) successfully merged out of 30662 (in 25 pairings) input.

    ## 12396 paired-reads (in 74 unique pairings) successfully merged out of 39656 (in 171 pairings) input.

    ## 13170 paired-reads (in 17 unique pairings) successfully merged out of 52111 (in 66 pairings) input.

    ## 4513 paired-reads (in 7 unique pairings) successfully merged out of 29136 (in 20 pairings) input.

    ## 10612 paired-reads (in 69 unique pairings) successfully merged out of 35833 (in 172 pairings) input.

    ## 359 paired-reads (in 4 unique pairings) successfully merged out of 34523 (in 40 pairings) input.

    ## 843 paired-reads (in 2 unique pairings) successfully merged out of 24736 (in 16 pairings) input.

    ## 9326 paired-reads (in 51 unique pairings) successfully merged out of 34394 (in 138 pairings) input.

    ## 1789 paired-reads (in 5 unique pairings) successfully merged out of 29019 (in 17 pairings) input.

    ## 540 paired-reads (in 3 unique pairings) successfully merged out of 33184 (in 16 pairings) input.

    ## 8818 paired-reads (in 60 unique pairings) successfully merged out of 35896 (in 149 pairings) input.

    ## 4307 paired-reads (in 6 unique pairings) successfully merged out of 39478 (in 25 pairings) input.

    ## 17955 paired-reads (in 21 unique pairings) successfully merged out of 19872 (in 52 pairings) input.

    ## 10463 paired-reads (in 65 unique pairings) successfully merged out of 33492 (in 167 pairings) input.

    ## 5920 paired-reads (in 6 unique pairings) successfully merged out of 34476 (in 39 pairings) input.

    ## 14576 paired-reads (in 10 unique pairings) successfully merged out of 27695 (in 29 pairings) input.

    ## 10429 paired-reads (in 73 unique pairings) successfully merged out of 35425 (in 177 pairings) input.

    ## 5496 paired-reads (in 4 unique pairings) successfully merged out of 39777 (in 26 pairings) input.

    ## 5627 paired-reads (in 4 unique pairings) successfully merged out of 31531 (in 30 pairings) input.

    ## 9419 paired-reads (in 65 unique pairings) successfully merged out of 35486 (in 179 pairings) input.

    ## 6759 paired-reads (in 10 unique pairings) successfully merged out of 46609 (in 36 pairings) input.

    ## 3484 paired-reads (in 9 unique pairings) successfully merged out of 24136 (in 30 pairings) input.

    ## 9604 paired-reads (in 51 unique pairings) successfully merged out of 27751 (in 134 pairings) input.

    ## 10708 paired-reads (in 10 unique pairings) successfully merged out of 24900 (in 36 pairings) input.

    ## 6752 paired-reads (in 5 unique pairings) successfully merged out of 27856 (in 16 pairings) input.

    ## 10291 paired-reads (in 57 unique pairings) successfully merged out of 37104 (in 134 pairings) input.

    ## 4595 paired-reads (in 7 unique pairings) successfully merged out of 39082 (in 36 pairings) input.

    ## 26642 paired-reads (in 7 unique pairings) successfully merged out of 26815 (in 18 pairings) input.

    ## 30014 paired-reads (in 12 unique pairings) successfully merged out of 30600 (in 33 pairings) input.

    ## 19565 paired-reads (in 5 unique pairings) successfully merged out of 19701 (in 17 pairings) input.

``` r
# Inspect the merger data.frame from the first sample
head(mergers[[1]])
```

    ##                                                                                                                                                                      sequence
    ## 1    CACCGCGGTCATACGATTAACCCAAACTAACGGGCCTACGGCGTAAAGCGTGTAAAAGATCTATTAATACTAAAGTTAAAATTTAACCAAGCCGTAAAAAGCTACCGTTAATATAAAATAAGCTACGAAAGTGACTTTATTAACTCTGATTACACGATAGCTAAGACC
    ## 2 CACCGCGGTTATACGAGAGGCCCAAATTGATGAAAAACGGCGTAAAGCGTGGTTAAGAAAAAAAAGAGAAAATATGGCCGAACAGCTTCAAAGCAGTTATACGCATCCGAAGTCACGAAGAACAATCACGAAAGTTGCCCTAAAACCTCCGATTCCACGAAAGCCATAAAA
    ## 3   CACCGCGGTTATACGAGAGGCCCAAGTTGACAACCACCGGCGTAAAGAGTGGTTATGGAAACACTATACTAAAGCCGAACACCCTCTAGGCTGTCATACGCACCTGAGGCTACGAAGCTCCCCCACGAAAGTGGCTTTATTCCTCCCTGAACCCACGACAGCTACGATA
    ## 4   CACCGCGGTTATACGAGAGGCCCAAGTTGACAACCACCGGCGTAAAGAGTGGTTATGGAAACACTATACTAAAGCCGAACACCCTCTAGGCTGTCATACGCACCTGAGACTACGAAGCTCCCCCACGAAAGTGGCTTTATTCCTCCCTGAACCCACGACAGCTACGATA
    ## 5   CACCGCAGTCATTTGATTAACCCAAATTAATAGGCCTGTGGTGTAAAACGTGTTAAAGATATTTCCATACAAAAGTTAAGACTTAACTAAGCCGTAAGAAGCTACAATGACCACAAAAAGAAGCTACGGGAGTGACTTCAATCCTTCTGACTACACAATAACTAAAACC
    ## 7   CACCGCGGTTATACGAGAGGCCCAAGTTGACAACCACCGGCGTAAAGAGTGGTTATGGAGACACTATACTAAAGCCGAACACCCTCTAGGCTGTCATACGCACCTGAGGCTACGAAGCTCCCCCACGAAAGTGGCTTTATTCCTCCCTGAACCCACGACAGCTACGATA
    ##   abundance forward reverse nmatch nmismatch nindel prefer accept
    ## 1     34197       1       1     32         0      0      2   TRUE
    ## 2      5937       2       2     29         0      0      2   TRUE
    ## 3       646       3       3     31         0      0      1   TRUE
    ## 4       322       3       4     31         0      0      1   TRUE
    ## 5       118       4       5     31         0      0      2   TRUE
    ## 7        64      13       3     31         0      0      2   TRUE

Make a sequence table

``` r
seqtab <- makeSequenceTable(mergers)
dim(seqtab)
```

    ## [1]  288 1841

``` r
# Inspect distribution of sequence lengths
table(nchar(getSequences(seqtab)))
```

    ## 
    ## 113 115 116 121 122 124 128 132 136 138 139 140 146 147 148 149 150 152 156 158 
    ##   1   1   3   1   1   1   5   1   3   1   1   1   2   4   2   4   1   1   1   1 
    ## 159 161 163 164 165 166 167 168 169 170 171 172 173 174 175 177 178 179 180 181 
    ##   1   1   2   1   4   5  21 337 917 298  44  63   8   6   1   2   3  11  32  20 
    ## 182 183 185 186 187 188 189 190 
    ##   3   1   2   3   3  11   1   4

Let’s remove the singletons and off-target sequences

``` r
seqtab2 <- seqtab[,nchar(colnames(seqtab)) %in% 162:182] # expanded the range based on Kim's data analysis
```

Remove chimeras

``` r
seqtab.nochim <- removeBimeraDenovo(seqtab2, method="consensus", multithread=TRUE, verbose=TRUE)
```

    ## Identified 805 bimeras out of 1778 input sequences.

``` r
dim(seqtab.nochim)
```

    ## [1] 288 973

Calculate frequency of chimeras

``` r
sum(seqtab.nochim)/sum(seqtab2)
```

    ## [1] 0.9933368

Track reads through the pipeline

``` r
getN <- function(x) sum(getUniques(x))
track <- cbind(out, sapply(dadaFs, getN), sapply(dadaRs, getN), sapply(mergers, getN), rowSums(seqtab.nochim))

colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
rownames(track) <- sample.names

head(track)
```

    ##                 input filtered denoisedF denoisedR merged nonchim
    ## e03719-plate1-a 42538    42283     41883     41907  41351   41293
    ## e03719-plate1-b 39121    38864     38439     38192  36137   36132
    ## e03719-plate2-a 42201    41611     40412     39472  32800   32705
    ## e03719-plate2-b 48427    47820     46529     45718  36985   36768
    ## e03719-plate3-a 28863    28589     28130     28064  26903   26862
    ## e03719-plate3-b 34303    33993     33364     32657  29182   29157

## Export files for taxonomy and samples/ASVs

``` r
 #make fasta file with ASVs
    asv_seqs=colnames(seqtab.nochim)
    for(i in 1:length(asv_seqs))
    {
        write.table(paste(">ASV",i, sep=""),file="csv_outputs/NFSfecal_MiFish_ASV_seqtable_rerun.csv", append=TRUE, col.names = F, row.names = F, quote=F)
        write.table(paste(asv_seqs[i], sep=""),file="csv_outputs/NFSfecal_MiFish_ASV_seqtable_rerun.csv", append=TRUE, col.names = F, row.names = F, quote=F)
    }
```

That’s the input for the FASTA blastn search.

Goal: change ASV headers to numbered ASVs that correspond to those
output in the FASTA file.

``` r
# Make map between brief names and full sequences
briefToSeq <- colnames(seqtab.nochim)
names(briefToSeq) <- paste0("ASV", seq(ncol(seqtab.nochim))) # Seq1, Seq2, ...
# Make new sequence table with brief names
st.brief <- seqtab.nochim
colnames(st.brief) <- names(briefToSeq)

# export the pool seq table with brief names:
write.csv(st.brief, file="csv_outputs/NFSfecal_MiFish_ASVtable_rerun.csv")
```

Now move on to the blastn taxonomy search.

## Taxonomy

Run blastn on sedna as well as using Kim’s custom gadid and salmon
databases for individual blasts.

``` sh
cat NFS_fecal_rerun_blastn_out | taxonkit lineage -c -i 14 > NFSfecal_rerun_mifish_taxlineage.txt

taxonkit reformat NFSfecal_rerun_mifish_taxlineage.txt -i 16 > NFSfecal_rerun_mifish_shorttaxlineage.txt
```

\*\*I cannot copy or move Kim’s gadid and salmon custom databases from
the eDNA VM. current location: /genetics/edna/custom_dbs

For this project, I could try running the custom blast on the VM to
quickly get the data.

### 

Look at the blastn output first and then determine if I want to use the
gadid and salmon databases.

``` r
taxonomy <-read_tsv("../data/NFSfecal_mifish_shorttaxlineage.txt", col_names = F)
```

    ## Rows: 52883 Columns: 17
    ## ── Column specification ────────────────────────────────────────────────────────
    ## Delimiter: "\t"
    ## chr  (6): X1, X2, X13, X14, X16, X17
    ## dbl (11): X3, X4, X5, X6, X7, X8, X9, X10, X11, X12, X15
    ## 
    ## ℹ Use `spec()` to retrieve the full column specification for this data.
    ## ℹ Specify the column types or set `show_col_types = FALSE` to quiet this message.

``` r
# first clean up the header
taxon_df <- taxonomy %>%
  select(-X2, -(X4:X16)) %>%  #remove unnecessary columns
  group_by(X1, X17) %>% # group by the sequence key and the full taxonomy to reduce duplicate entries
  unique() %>% # doing that reduced the number of entries significantly
  rename(ASV=X1, perc_id=X3, taxonomy=X17) %>% #rename headers
  filter(!str_detect(taxonomy, "environmental")) %>% # filter out any environmental samples
  filter(!str_detect(taxonomy, "synthetic")) %>% # filter out any synthetic "samples"
  filter(!str_detect(taxonomy, "bacterium")) %>%
  filter(!str_detect(taxonomy, "bacteria")) %>%
  filter(!str_detect(taxonomy, "cultured")) %>% # formatting the taxonomy variables
  filter(str_detect(taxonomy, ";")) %>%
  separate(taxonomy, into=c("kingdom", "phylum", "class", "order", "family", "genus", "species"), sep = ";") %>% 
  filter(!str_detect(species, " x ")) %>% # remove hybrids
  # remove other stuff that isn't on-target or out of range
  filter(!species %in% c("Homo sapiens", "Canis lupus", "Oncorhynchus kawamurae", "Ammodytes japonicus", "Sebastes baramenuke", "Sebastes cheni", "Sebastes inermis", "uncultured bacterium", "Hexagrammos otakii")) %>% # remove species outside of their range
  filter(!str_detect(species, " sp. ")) %>%
  filter(!genus %in% c("Sus", "Bos", "Gorilla")) %>% # remove non-marine mammals
  filter(!order %in% c("Primates"))
```

## what non-fish are here?

``` r
not_Actinopteri <- taxon_df %>%
  ungroup() %>%
  filter(class != "Actinopteri") %>%
  select(species, genus, family, order, class, phylum) %>%
  unique() %>%
  select(species)

not_Actinopteri
```

    ## # A tibble: 3 × 1
    ##   species            
    ##   <chr>              
    ## 1 Callorhinus ursinus
    ## 2 Eumetopias jubatus 
    ## 3 Hydrolagus colliei

## now look at the fish and figure out what taxa are in/out of our range

``` r
to_check_range <- taxon_df %>%
  ungroup() %>%
  filter(class == "Actinopteri") %>%
  select(species, genus, family, order, class, phylum) %>%
  unique()
```

## check ranges for species using rfishbase

## also at this step, check

``` r
#first, validate species names using rfishbase synonyms
spp_df <- synonyms(to_check_range$species) # this takes a few minutes
```

    ## duckdb is storing downloaded extensions and secrets under ~/.duckdb:
    ## ℹ /Users/diana.baetscher/.duckdb
    ## This persists across sessions and is shared with the DuckDB CLI and other clients.
    ## ℹ Run duckdb(shared_home = FALSE) to use a temporary directory instead.
    ## ℹ See ?duckdb_storage for details and alternatives.
    ## Joining with `by = join_by(Subfamily, GenCode, FamCode)`
    ## Joining with `by = join_by(FamCode)`
    ## Joining with `by = join_by(Order, Ordnum, Class, ClassNum)`
    ## Joining with `by = join_by(Class, ClassNum)`

``` r
syn <- spp_df %>%
  filter(Status == "synonym")

# this performs the by-row substitution for the synonyms
to_check_range2 <- to_check_range %>%
  left_join(., spp_df, by = c("species" = "synonym")) %>%
  #filter(Status == "synonym") %>%
  mutate(validated_species = ifelse(Status == "synonym", Species, species))

to_check_range2 %>%
  filter(validated_species != species) %>%
  select(species, Species, validated_species)
```

    ## # A tibble: 8 × 3
    ##   species                  Species                 validated_species      
    ##   <chr>                    <chr>                   <chr>                  
    ## 1 Gadus ogac               Gadus macrocephalus     Gadus macrocephalus    
    ## 2 Sebastes matsubarae      Sebastes matsubarai     Sebastes matsubarai    
    ## 3 Cottus poecilopus        Alpinocottus poecilopus Alpinocottus poecilopus
    ## 4 Embassichthys bathybius  Microstomus bathybius   Microstomus bathybius  
    ## 5 Kareius bicoloratus      Platichthys bicoloratus Platichthys bicoloratus
    ## 6 Cleisthenes herzensteini Cleisthenes pinetorum   Cleisthenes pinetorum  
    ## 7 Polypera greeni          Liparis greeni          Liparis greeni         
    ## 8 Sardinops melanosticta   Sardinops sagax         Sardinops sagax

This is a little bit funky for the Sardinops species. The rest look ok.

``` r
# this loads a large table into memory
# but doesn't take long
fishbase_spp <- fb_tbl("species")
head(fishbase_spp)
```

    ## # A tibble: 6 × 102
    ##   SpecCode Genus             Species SpeciesRefNo Author FBname PicPreferredName
    ##      <int> <chr>             <chr>          <int> <chr>  <chr>  <chr>           
    ## 1    64588 Aapticheilichthys webste…        78622 (Hube… <NA>   Prweb_u0.jpg    
    ## 2    16239 Aaptosyax         grypus         10431 Rainb… Giant… Aagry_u0.gif    
    ## 3     2347 Abactochromis     labros…        85491 (Trew… <NA>   Melab_u0.jpg    
    ## 4    62612 Abalistes         filame…        54835 Matsu… <NA>   Abfil_u0.jpg    
    ## 5        9 Abalistes         stella…         9770 (Anon… Starr… Abste_u4.jpg    
    ## 6    11144 Abantennarius     analis          6773 Schul… Tailj… Anana_u2.jpg    
    ## # ℹ 95 more variables: PicPreferredNameM <chr>, PicPreferredNameF <chr>,
    ## #   PicPreferredNameJ <chr>, FamCode <int>, Subfamily <chr>, GenCode <int>,
    ## #   SubGenCode <int>, BodyShapeI <chr>, Source <chr>, AuthorRef <int>,
    ## #   Remark <chr>, TaxIssue <int>, Fresh <int>, Brack <int>, Saltwater <int>,
    ## #   DemersPelag <chr>, AirBreathing <chr>, AirBreathingRef <int>, AnaCat <chr>,
    ## #   MigratRef <int>, DepthRangeShallow <int>, DepthRangeDeep <int>,
    ## #   DepthRangeRef <int>, DepthRangeComShallow <int>, DepthRangeComDeep <int>, …

``` r
# get distribution info
spp_distribution <- faoareas(to_check_range2$validated_species) %>%
  select(Species, FAO) %>%
  unique()
```

    ## Joining with `by = join_by(SpecCode)`

``` r
# add column to designate if we will consider a species as "in range"- for this study, this will be NE Pacific and Arctic Ocean
spp_distribution_range <- spp_distribution %>%
  mutate(in_range = ifelse(is.na(FAO), NA, "no"),
         in_range = ifelse(FAO == "Pacific, Northeast", "yes", in_range))
          #in_range = ifelse(FAO == "Arctic Ocean", "yes", in_range)) # not expecting arctic species, but leaving this in

# confirm that the species look appropriate
# add back synonyms that could be in the blastn output
syn_to_addback <- spp_distribution_range %>%
  inner_join(., syn) %>%
  filter(in_range == "yes") %>%
  select(Species, synonym, FAO, in_range) %>%
  unique() %>%
  rename(species = Species)
```

    ## Joining with `by = join_by(Species)`

``` r
# keep just a list of spp names and yes/no/NA for "in range"  - this way we can keep track of what spp didn't have any reference information in fishbase to determine range
spp_in_range <- spp_distribution_range %>%
  select(Species, FAO, in_range) %>%
  filter(in_range == "yes") %>%
  unique() %>%
  rename(species = Species) 

all_taxa_in_range <- bind_rows(spp_in_range, syn_to_addback, not_Actinopteri) %>%
  select(species) %>%
  unique()
# some Atlantic species end up in there because of the Arctic...
```

147 taxa in range.

``` r
# keep species that are within the appropriate distribution
taxa_in_range <- taxon_df %>%
  inner_join(., all_taxa_in_range)
```

    ## Joining with `by = join_by(species)`

``` r
# blastn results that are excluded based on distributions
taxon_df %>%
  ungroup() %>%
  anti_join(., all_taxa_in_range) %>%
  select(species) %>%
  unique()
```

    ## Joining with `by = join_by(species)`

    ## # A tibble: 128 × 1
    ##    species                  
    ##    <chr>                    
    ##  1 Oncorhynchus chrysogaster
    ##  2 Oncorhynchus gilae       
    ##  3 Gadus morhua             
    ##  4 Gadus finnmarchicus      
    ##  5 Arctogadus glacialis     
    ##  6 Gadus ogac               
    ##  7 Merlangius merlangus     
    ##  8 Melanogrammus aeglefinus 
    ##  9 Acipenser fulvescens     
    ## 10 Acipenser gueldenstaedtii
    ## # ℹ 118 more rows

These all look reasonable to exclude.

Now, using those data, let’s go through this procedure to identify the
appropriate taxonomic level for each sequence.

There are four categories: 1. sequences that match a single species
unambiguously (the minority)

Sequences that match multiple species are divided in three categories:
2. top matches \> 2% identity than second-ranked matches 3. top matches
\< 2% identity than second-ranked matches 4. Multiple top matches with
the same % identity

``` r
# 1. sequences that are unambiguously a single species
single_spp_seqs <- taxa_in_range %>% 
  group_by(ASV, species) %>%
  tally() %>% # how many species per ASV?
  group_by(ASV) %>%
  select(-n) %>%
  add_tally(name = "n_taxa") %>%
  filter(n_taxa == 1)
  
single_spp_seqs %>%
  left_join(., taxa_in_range) %>%
  select(perc_id, ASV, species)
```

    ## Joining with `by = join_by(ASV, species)`

    ## # A tibble: 387 × 3
    ## # Groups:   ASV [251]
    ##    perc_id ASV    species                 
    ##      <dbl> <chr>  <chr>                   
    ##  1   100   ASV1   Callorhinus ursinus     
    ##  2    99.4 ASV1   Callorhinus ursinus     
    ##  3    99.4 ASV10  Callorhinus ursinus     
    ##  4    98.8 ASV10  Callorhinus ursinus     
    ##  5   100   ASV100 Syngnathus leptorhynchus
    ##  6    99.4 ASV100 Syngnathus leptorhynchus
    ##  7    99.4 ASV11  Callorhinus ursinus     
    ##  8    98.8 ASV11  Callorhinus ursinus     
    ##  9    99.4 ASV12  Callorhinus ursinus     
    ## 10    98.8 ASV12  Callorhinus ursinus     
    ## # ℹ 377 more rows

How many species do those ASVs represent?

``` r
single_spp_seqs %>%
  ungroup() %>%
  select(species) %>%
  unique()
```

    ## # A tibble: 37 × 1
    ##    species                    
    ##    <chr>                      
    ##  1 Callorhinus ursinus        
    ##  2 Syngnathus leptorhynchus   
    ##  3 Pleurogrammus monopterygius
    ##  4 Engraulis mordax           
    ##  5 Eumetopias jubatus         
    ##  6 Enophrys bison             
    ##  7 Citharichthys stigmaeus    
    ##  8 Oncorhynchus tshawytscha   
    ##  9 Leuroglossus schmidti      
    ## 10 Stenobrachius leucopsarus  
    ## # ℹ 27 more rows

37 species represented by a single ASV

``` r
# remove the single-species seqs from the dataframe and then rank the hits by % identity for the remaining seqs
seq_id_diff <- taxa_in_range %>%
  anti_join(., single_spp_seqs) %>%
  group_by(ASV, species, genus, family, order, class, phylum, kingdom) %>%
    mutate(seq_percID = max(perc_id)) %>%
    group_by(ASV, species, genus, family, order, class, phylum, kingdom, seq_percID) %>%
  summarise(max(seq_percID)) %>% # take just the top hit for each taxon (for each sequence)
  select(-`max(seq_percID)`) %>%
  ungroup() %>%
  group_by(ASV) %>%
      mutate(id_rank = rank(desc(seq_percID), ties.method = "min")) %>% # rank the taxonomic hits per sequence by % id
       mutate(top_perc = max(seq_percID)) %>% # designate the highest % id for the best taxonomic hit in each sequence (in some, but not all cases, this is 100%)   
      mutate(diff = top_perc - seq_percID) %>% # calculate the difference between the % identity of the top hit and each subsequent taxonomic hit
        arrange(diff)
```

    ## Joining with `by = join_by(ASV, species)`
    ## `summarise()` has regrouped the output.

``` r
seq_id_diff %>%
  filter(diff > 0.5)
```

    ## # A tibble: 1,503 × 12
    ## # Groups:   ASV [329]
    ##    ASV    species     genus family order class phylum kingdom seq_percID id_rank
    ##    <chr>  <chr>       <chr> <chr>  <chr> <chr> <chr>  <chr>        <dbl>   <int>
    ##  1 ASV229 Glyptoceph… Glyp… Pleur… Pleu… Acti… Chord… Eukary…       98.8       2
    ##  2 ASV325 Stenobrach… Sten… Mycto… Myct… Acti… Chord… Eukary…       98.3       2
    ##  3 ASV35  Stenobrach… Sten… Mycto… Myct… Acti… Chord… Eukary…       99.4       2
    ##  4 ASV38  Stenobrach… Sten… Mycto… Myct… Acti… Chord… Eukary…       99.4       2
    ##  5 ASV442 Stenobrach… Sten… Mycto… Myct… Acti… Chord… Eukary…       98.3       2
    ##  6 ASV475 Stenobrach… Sten… Mycto… Myct… Acti… Chord… Eukary…       98.3       2
    ##  7 ASV534 Stenobrach… Sten… Mycto… Myct… Acti… Chord… Eukary…       98.3       2
    ##  8 ASV61  Stenobrach… Sten… Mycto… Myct… Acti… Chord… Eukary…       98.3       2
    ##  9 ASV697 Stenobrach… Sten… Mycto… Myct… Acti… Chord… Eukary…       98.3       2
    ## 10 ASV746 Stenobrach… Sten… Mycto… Myct… Acti… Chord… Eukary…       98.3       2
    ## # ℹ 1,493 more rows
    ## # ℹ 2 more variables: top_perc <dbl>, diff <dbl>

``` r
# salmon with 100% sequence matches?
seq_id_diff %>%
  filter(genus == "Oncorhynchus") %>%
  filter(seq_percID != 100) %>%
  arrange(ASV)
```

    ## # A tibble: 258 × 12
    ## # Groups:   ASV [61]
    ##    ASV    species     genus family order class phylum kingdom seq_percID id_rank
    ##    <chr>  <chr>       <chr> <chr>  <chr> <chr> <chr>  <chr>        <dbl>   <int>
    ##  1 ASV115 Oncorhynch… Onco… Salmo… Salm… Acti… Chord… Eukary…       99.4       1
    ##  2 ASV115 Oncorhynch… Onco… Salmo… Salm… Acti… Chord… Eukary…       98.8       2
    ##  3 ASV115 Oncorhynch… Onco… Salmo… Salm… Acti… Chord… Eukary…       98.8       2
    ##  4 ASV115 Oncorhynch… Onco… Salmo… Salm… Acti… Chord… Eukary…       98.8       2
    ##  5 ASV115 Oncorhynch… Onco… Salmo… Salm… Acti… Chord… Eukary…       98.2       5
    ##  6 ASV117 Oncorhynch… Onco… Salmo… Salm… Acti… Chord… Eukary…       98.8       1
    ##  7 ASV117 Oncorhynch… Onco… Salmo… Salm… Acti… Chord… Eukary…       98.2       2
    ##  8 ASV145 Oncorhynch… Onco… Salmo… Salm… Acti… Chord… Eukary…       99.4       1
    ##  9 ASV145 Oncorhynch… Onco… Salmo… Salm… Acti… Chord… Eukary…       98.8       2
    ## 10 ASV145 Oncorhynch… Onco… Salmo… Salm… Acti… Chord… Eukary…       98.8       2
    ## # ℹ 248 more rows
    ## # ℹ 2 more variables: top_perc <dbl>, diff <dbl>

``` r
# salmon
seq_id_diff %>%
  filter(genus == "Oncorhynchus") %>%
  arrange(ASV, id_rank) %>%
  filter(diff < 1) # remove potential hits that are >1% different
```

    ## # A tibble: 181 × 12
    ## # Groups:   ASV [61]
    ##    ASV    species     genus family order class phylum kingdom seq_percID id_rank
    ##    <chr>  <chr>       <chr> <chr>  <chr> <chr> <chr>  <chr>        <dbl>   <int>
    ##  1 ASV115 Oncorhynch… Onco… Salmo… Salm… Acti… Chord… Eukary…       99.4       1
    ##  2 ASV115 Oncorhynch… Onco… Salmo… Salm… Acti… Chord… Eukary…       98.8       2
    ##  3 ASV115 Oncorhynch… Onco… Salmo… Salm… Acti… Chord… Eukary…       98.8       2
    ##  4 ASV115 Oncorhynch… Onco… Salmo… Salm… Acti… Chord… Eukary…       98.8       2
    ##  5 ASV117 Oncorhynch… Onco… Salmo… Salm… Acti… Chord… Eukary…       98.8       1
    ##  6 ASV117 Oncorhynch… Onco… Salmo… Salm… Acti… Chord… Eukary…       98.2       2
    ##  7 ASV145 Oncorhynch… Onco… Salmo… Salm… Acti… Chord… Eukary…       99.4       1
    ##  8 ASV145 Oncorhynch… Onco… Salmo… Salm… Acti… Chord… Eukary…       98.8       2
    ##  9 ASV145 Oncorhynch… Onco… Salmo… Salm… Acti… Chord… Eukary…       98.8       2
    ## 10 ASV159 Oncorhynch… Onco… Salmo… Salm… Acti… Chord… Eukary…       99.4       1
    ## # ℹ 171 more rows
    ## # ℹ 2 more variables: top_perc <dbl>, diff <dbl>

``` r
  # group_by(ASV) %>%
  # add_tally() %>%
  # filter(n == 1) %>%
  # tally() %>%
  # left_join(., seq_id_diff) %>%
  # filter(diff < 0.5)
```

``` r
seq_id_diff %>%
  filter(genus == "Gadus") %>%
  filter(seq_percID == 100) %>%
  arrange(ASV)
```

    ## # A tibble: 9 × 12
    ## # Groups:   ASV [7]
    ##   ASV    species      genus family order class phylum kingdom seq_percID id_rank
    ##   <chr>  <chr>        <chr> <chr>  <chr> <chr> <chr>  <chr>        <dbl>   <int>
    ## 1 ASV142 Gadus chalc… Gadus Gadid… Gadi… Acti… Chord… Eukary…        100       1
    ## 2 ASV15  Gadus chalc… Gadus Gadid… Gadi… Acti… Chord… Eukary…        100       1
    ## 3 ASV193 Gadus chalc… Gadus Gadid… Gadi… Acti… Chord… Eukary…        100       1
    ## 4 ASV193 Gadus macro… Gadus Gadid… Gadi… Acti… Chord… Eukary…        100       1
    ## 5 ASV196 Gadus chalc… Gadus Gadid… Gadi… Acti… Chord… Eukary…        100       1
    ## 6 ASV21  Gadus chalc… Gadus Gadid… Gadi… Acti… Chord… Eukary…        100       1
    ## 7 ASV21  Gadus macro… Gadus Gadid… Gadi… Acti… Chord… Eukary…        100       1
    ## 8 ASV51  Gadus macro… Gadus Gadid… Gadi… Acti… Chord… Eukary…        100       1
    ## 9 ASV83  Gadus macro… Gadus Gadid… Gadi… Acti… Chord… Eukary…        100       1
    ## # ℹ 2 more variables: top_perc <dbl>, diff <dbl>

Now I have the single best entry for each species for each sequence
ranked with the difference between the first and second ranked entries
calculated.

For sequences with multiple top hits, where the difference between
ranked taxa = 0, I will end up defaulting to genus- or family-level ID
(or carrying the individual species info around in some capacity). I
will do the same for any sequences where the difference betweeen the
first and second ranked taxa is \< 0.5%.

Figure out which differences are \> 0.5% and eliminate those first?

``` r
# filter out any taxa that are >1% less matching identity than the top taxonomic hit for a given sequence
to_remove_low_perc_hits <- seq_id_diff %>%
  ungroup() %>%
  group_by(ASV) %>%
  filter(diff > 0.5) # using a 0.5% threshold, there are 1719 rows in this df

keepers <- seq_id_diff %>%
  anti_join(to_remove_low_perc_hits)
```

    ## Joining with `by = join_by(ASV, species, genus, family, order, class, phylum,
    ## kingdom, seq_percID, id_rank, top_perc, diff)`

``` r
# this data frame includes only those taxonomic hits that should be considered.
# so now I need to determine whether they should be assigned to genus, family, order, etc. 

# Single-species matches now that we've filtered based on percent identity
singleton_df <- keepers %>%
  select(ASV) %>%
  tally() %>%
  filter(n == 1) %>% # these are the seqs that now have only a single match
  left_join(keepers) %>%
  select(-n) %>%
  bind_rows(single_spp_seqs) %>% # combine the single spp data
  mutate(taxonomic_level = "species") %>%
  mutate(taxon = species)
```

    ## Joining with `by = join_by(ASV)`

``` r
## Genus-level matches
# remove the singletons from the bigger df 
single_genus <- keepers %>%
  anti_join(., singleton_df, by = "ASV") %>% # at best, these should be genus-level matches
  group_by(ASV, genus) %>%
  tally() %>%
  ungroup() %>%
  group_by(ASV) %>%
  tally() %>%
  filter(n == 1) %>% # seqs that match a single genus
  select(-n) %>%
  left_join(., keepers) %>%
  mutate(taxonomic_level = "genus") %>%
  mutate(taxon = genus)
```

    ## Joining with `by = join_by(ASV)`

``` r
## Family-level matches
single_family <- keepers %>%
  anti_join(., singleton_df, by = "ASV") %>%
  anti_join(., single_genus) %>%
  group_by(ASV, family) %>%
  tally() %>%
  ungroup() %>%
  group_by(ASV) %>%
  tally() %>%
  filter(n == 1) %>% # seqs that match a single family
  select(-n) %>%
  left_join(., keepers) %>%
  mutate(taxonomic_level = "family") %>%
  mutate(taxon = family)
```

    ## Joining with `by = join_by(ASV, species, genus, family, order, class, phylum,
    ## kingdom, seq_percID, id_rank, top_perc, diff)`
    ## Joining with `by = join_by(ASV)`

``` r
## Order-level matches
single_order <- keepers %>%
 anti_join(., singleton_df, by = "ASV") %>%
  anti_join(., single_genus) %>%
  anti_join(., single_family) %>%
  group_by(ASV, order) %>%
  tally() %>%
  ungroup() %>%
  group_by(ASV) %>%
  tally() %>%
  filter(n == 1) %>% # seqs that match a single order
  select(-n) %>%
  left_join(., keepers) %>%
  mutate(taxonomic_level = "order") %>%
  mutate(taxon = order)
```

    ## Joining with `by = join_by(ASV, species, genus, family, order, class, phylum,
    ## kingdom, seq_percID, id_rank, top_perc, diff)`
    ## Joining with `by = join_by(ASV, species, genus, family, order, class, phylum,
    ## kingdom, seq_percID, id_rank, top_perc, diff)`
    ## Joining with `by = join_by(ASV)`

``` r
## Class-level matches
single_class <- keepers %>%
  anti_join(., singleton_df, by = "ASV") %>%
  anti_join(., single_genus) %>%
  anti_join(., single_family) %>%
  anti_join(., single_order) %>%
  group_by(ASV, class) %>%
  tally() %>%
  ungroup() %>%
  group_by(ASV) %>%
  tally() %>% 
  filter(n == 1) %>% # seqs that match a single class
  select(-n) %>%
  left_join(., keepers) %>%
  mutate(taxonomic_level = "class") %>%
  mutate(taxon = class)
```

    ## Joining with `by = join_by(ASV, species, genus, family, order, class, phylum,
    ## kingdom, seq_percID, id_rank, top_perc, diff)`
    ## Joining with `by = join_by(ASV, species, genus, family, order, class, phylum,
    ## kingdom, seq_percID, id_rank, top_perc, diff)`
    ## Joining with `by = join_by(ASV, species, genus, family, order, class, phylum,
    ## kingdom, seq_percID, id_rank, top_perc, diff)`
    ## Joining with `by = join_by(ASV)`

``` r
# no higher level taxonomy was relevant in this dataset.
```

``` r
# combine those sub-dataframes
tax_df_w_gadidSalmon <- bind_rows(singleton_df, single_genus, single_family, single_order, single_class) %>%
  select(-id_rank, -top_perc, -diff, -seq_percID, -n_taxa) %>%
  unique()
```

Create output taxonomy data frames

``` r
uncollapsed_taxonomy <- tax_df_w_gadidSalmon %>%
  #select(-top_perc, -id_rank) %>%
  unique()

# quick look at the taxonomy before collapsing it:
uncollapsed_taxonomy %>%
  write_csv("csv_outputs/fecal_rerun_inrange_uncollapsed_taxonomy_mifish.csv")

# and then collapse that down to just a single taxon per ASV
collapsed_taxonomy <- uncollapsed_taxonomy %>%
  select(ASV, taxon, taxonomic_level) %>%
  unique()

# then remove those high level taxonomic assignments that aren't informative
collapsed_taxonomy %>%
  #filter(!taxonomic_level %in% c("class", "order")) %>%
  select(-ASV) %>%
  unique()
```

    ## # A tibble: 67 × 2
    ##    taxon                     taxonomic_level
    ##    <chr>                     <chr>          
    ##  1 Leuroglossus schmidti     species        
    ##  2 Oncorhynchus nerka        species        
    ##  3 Oncorhynchus keta         species        
    ##  4 Gadus chalcogrammus       species        
    ##  5 Stenobrachius leucopsarus species        
    ##  6 Zaprora silenus           species        
    ##  7 Blepsias cirrhosus        species        
    ##  8 Ophiodon elongatus        species        
    ##  9 Ammodytes personatus      species        
    ## 10 Hippoglossus stenolepis   species        
    ## # ℹ 57 more rows

``` r
collapsed_taxonomy %>%
  select(-ASV) %>%
  unique() %>%
  group_by(taxonomic_level) %>%
  tally()
```

    ## # A tibble: 3 × 2
    ##   taxonomic_level     n
    ##   <chr>           <int>
    ## 1 family              4
    ## 2 genus              15
    ## 3 species            48

``` r
collapsed_taxonomy %>%
  write_csv("csv_outputs/fecal_rerun_inrange_collapsed_fecal_mifish_taxonomy.csv")
```

67 total unique species

Unfortunately, it looks like the re-run didn’t eliminate all of the
nearshore species… i.e., shiner perch and buffalo sculpin are still in
there.

### Read in taxonomy and data files if not beginning from raw sequencing reads

``` r
# quick look at the taxonomy before collapsing it:
uncollapsed_taxonomy <- read_csv("csv_outputs/fecal_rerun_inrange_uncollapsed_taxonomy_mifish.csv")
```

    ## Rows: 1184 Columns: 10
    ## ── Column specification ────────────────────────────────────────────────────────
    ## Delimiter: ","
    ## chr (10): ASV, species, genus, family, order, class, phylum, kingdom, taxono...
    ## 
    ## ℹ Use `spec()` to retrieve the full column specification for this data.
    ## ℹ Specify the column types or set `show_col_types = FALSE` to quiet this message.

``` r
collapsed_taxonomy <- read_csv("csv_outputs/fecal_rerun_inrange_collapsed_fecal_mifish_taxonomy.csv")
```

    ## Rows: 643 Columns: 3
    ## ── Column specification ────────────────────────────────────────────────────────
    ## Delimiter: ","
    ## chr (3): ASV, taxon, taxonomic_level
    ## 
    ## ℹ Use `spec()` to retrieve the full column specification for this data.
    ## ℹ Specify the column types or set `show_col_types = FALSE` to quiet this message.

Look at how many reads each sample got:

``` r
df <- read_csv("csv_outputs/NFSfecal_MiFish_ASVtable_rerun.csv") %>%
  rename(sample = `...1`)
```

    ## New names:
    ## Rows: 288 Columns: 974
    ## ── Column specification
    ## ──────────────────────────────────────────────────────── Delimiter: "," chr
    ## (1): ...1 dbl (973): ASV1, ASV2, ASV3, ASV4, ASV5, ASV6, ASV7, ASV8, ASV9,
    ## ASV10, ASV1...
    ## ℹ Use `spec()` to retrieve the full column specification for this data. ℹ
    ## Specify the column types or set `show_col_types = FALSE` to quiet this message.
    ## • `` -> `...1`

``` r
# reformat
sample_df <- df %>%
  pivot_longer(2:length(df), names_to = "ASV", values_to = "reads") %>%
  filter(reads > 0) %>%
  separate(sample, into = c("ablg", "plate", "replicate"), remove = F)
```

    ## Warning: Expected 3 pieces. Missing pieces filled with `NA` in 73 rows [4329, 4330,
    ## 4331, 4332, 4333, 4334, 4335, 4336, 4337, 4338, 4339, 4340, 4341, 4342, 4343,
    ## 4344, 4345, 4346, 4347, 4348, ...].

``` r
head(sample_df)
```

    ## # A tibble: 6 × 6
    ##   sample          ablg   plate  replicate ASV   reads
    ##   <chr>           <chr>  <chr>  <chr>     <chr> <dbl>
    ## 1 e03719-plate1-a e03719 plate1 a         ASV1  34197
    ## 2 e03719-plate1-a e03719 plate1 a         ASV3    646
    ## 3 e03719-plate1-a e03719 plate1 a         ASV6    322
    ## 4 e03719-plate1-a e03719 plate1 a         ASV8      9
    ## 5 e03719-plate1-a e03719 plate1 a         ASV27  5937
    ## 6 e03719-plate1-a e03719 plate1 a         ASV40   118

``` r
sample_df %>%
  left_join(., collapsed_taxonomy, by = "ASV") %>%
  separate(sample, into = c("id", "plate", "rep")) %>%
  ggplot(aes(x = id, y = reads, fill = taxon)) +
  geom_bar(stat = "identity") +
  facet_grid(rows = vars(plate), cols = vars(rep), space = "free", scales = "free") +
  theme_bw() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 90)
  )
```

    ## Warning: Expected 3 pieces. Missing pieces filled with `NA` in 73 rows [4329, 4330,
    ## 4331, 4332, 4333, 4334, 4335, 4336, 4337, 4338, 4339, 4340, 4341, 4342, 4343,
    ## 4344, 4345, 4346, 4347, 4348, ...].

![](fecal-mifish-rerun_files/figure-gfm/unnamed-chunk-23-1.png)<!-- -->
Most samples had a decent number of reads, it’s just that some of them
are primarily fur seal reads, which would be typical of cases when very
little/no prey DNA is available.

Stuff in the extraction blanks?

``` r
sample_df %>%
  filter(reads > 0) %>%
  left_join(., collapsed_taxonomy, by = "ASV") %>%
  filter(str_detect(sample, "EB")) %>%
   separate(sample, into = c("id", "plate", "rep")) %>%
  ggplot(aes(x = id, y = reads, fill = reorder(taxon, -reads))) +
  geom_bar(stat = "identity") +
  facet_grid(rows = vars(plate), cols = vars(rep), space = "free", scales = "free") +
  theme_bw() +
  theme(
    legend.position = "right",
    axis.text.x = element_text(angle = 90)
  )
```

![](fecal-mifish-rerun_files/figure-gfm/closer-look-at-extraction-blanks-1.png)<!-- -->
Particularly plate 2 has a really consistent pattern of reads in the
extraction blanks. That suggests contamination (in this case, with
nearshore, eelgrass species).

Also look at the negative controls:

``` r
sample_df %>%
 filter(reads > 0) %>%
  left_join(., collapsed_taxonomy, by = "ASV") %>%
  filter(str_detect(sample, "NC")) %>%
  separate(sample, into = c("id", "plate", "rep")) %>%
   ggplot(aes(x = id, y = reads, fill = reorder(taxon, -reads))) +
  geom_bar(stat = "identity") +
  facet_grid(rows = vars(plate), cols = vars(rep), space = "free", scales = "free") +
  theme_bw() +
  theme(
    legend.position = "right",
    axis.text.x = element_text(angle = 90)
  )
```

    ## Warning: Expected 3 pieces. Missing pieces filled with `NA` in 49 rows [1, 2, 3, 4, 5,
    ## 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, ...].

![](fecal-mifish-rerun_files/figure-gfm/negative-controls1-1.png)<!-- -->
The negative control for plate 2 similarly shows contamination
consistent with the extraction blanks.

If we remove plate 2, what does that look like?

``` r
sample_df %>%
 filter(reads > 0) %>%
  left_join(., collapsed_taxonomy, by = "ASV") %>%
  filter(str_detect(sample, "NC")) %>%
  separate(sample, into = c("id", "plate", "rep")) %>%
  filter(plate != "plate2") %>%
   ggplot(aes(x = id, y = reads, fill = reorder(taxon, -reads))) +
  geom_bar(stat = "identity") +
  facet_grid(rows = vars(plate), cols = vars(rep), space = "free", scales = "free") +
  theme_bw() +
  theme(
    legend.position = "right",
    axis.text.x = element_text(angle = 90)
  )
```

    ## Warning: Expected 3 pieces. Missing pieces filled with `NA` in 49 rows [1, 2, 3, 4, 5,
    ## 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, ...].

![](fecal-mifish-rerun_files/figure-gfm/negative-controls-without-plate2-1.png)<!-- -->
Notably, even without plate 2, there are \>6000 reads in the negative
control for plate 1 and 1200 reads in the negative for plate 3. The
species represented are the most abundant in the dataset, which is what
we’d expect.

Ok, given that contamination, I can remove plate 2 all together and then
see what I can do about the mock community species by filtering based on
controls.

``` r
sample_metadata <- readxl::read_xlsx("../data/NFS_metadata_20241001.xlsx")
```

# Look at positive and negative controls

``` r
sample_df %>%
  filter(ablg == "PC") %>%
  left_join(., collapsed_taxonomy) %>%
  ggplot(aes(x = sample, y = reads, fill = taxon)) +
  geom_bar(stat = "identity")
```

    ## Joining with `by = join_by(ASV)`

![](fecal-mifish-rerun_files/figure-gfm/positive-control-1.png)<!-- -->
Sturgeon, our positive control species doesn’t show up because it’s
technically out of geographic range.

If we look at just the stuff that got into the PC that shouldn’t be
there, excluding Plate 2:

``` r
sample_df %>%
  filter(ablg == "PC") %>%
  left_join(., collapsed_taxonomy) %>%
  filter(sample != "PC-plate2") %>%
  filter(!is.na(taxon)) %>%
  # and what if we exclude fur seal?
  #filter(taxon != "Callorhinus ursinus") %>%
  ggplot(aes(x = sample, y = reads, fill = taxon)) +
  geom_bar(stat = "identity")
```

    ## Joining with `by = join_by(ASV)`

![](fecal-mifish-rerun_files/figure-gfm/index-hopping-species-in-the-positive-control-1.png)<!-- -->
All of those are reasonable prey species, and the index-hopping seems to
cause a maximum of ~400 reads of Oncorhynchus to be in the PC when it
shouldn’t be.

``` r
sample_df %>%
  filter(ablg == "NC") %>%
  left_join(., collapsed_taxonomy) %>%
  #filter(!taxon %in% c("Callorhinus ursinus", "Leuroglossus schmidti")) %>%
  filter(sample != "NC-plate2") %>%
  ggplot(aes(x = sample, y = reads, fill = taxon)) +
  geom_bar(stat = "identity") 
```

    ## Joining with `by = join_by(ASV)`

![](fecal-mifish-rerun_files/figure-gfm/negative-controls-1.png)<!-- -->
Trying to determine if there’s a good way to remove species detections
that are likely caused by contamination from the eelgrass mock community
samples - in addition to removing the data from plate 2.

What species were actually in the mock communities?

``` r
mocks <- readxl::read_xlsx("../data/mock_community_species_contamination.xlsx", sheet = "mock_communities")
```

    ## New names:
    ## • `` -> `...16`

``` r
sample_df %>%
  filter(ablg == "NC") %>%
  left_join(., collapsed_taxonomy) %>%
  inner_join(., mocks, by = c("taxon" = "Scientific name")) %>%
   ggplot(aes(x = sample, y = reads, fill = taxon)) +
  geom_bar(stat = "identity") 
```

    ## Joining with `by = join_by(ASV)`

![](fecal-mifish-rerun_files/figure-gfm/unnamed-chunk-24-1.png)<!-- -->
It seems like these are all likely candidates for removal from scat
samples. Notably, only sockeye salmon is present in plates 1 and 3. But
sockeye could also be a reasonable prey item from Bogosolof.

``` r
sample_df %>%
  left_join(., collapsed_taxonomy) %>%
  inner_join(., mocks, by = c("taxon" = "Scientific name")) %>%
  filter(!is.na(taxon)) %>%
  filter(!str_detect(taxon, "Oncorhynchus")) %>%
  ggplot(aes(x = ablg, y = reads, fill = taxon)) +
  geom_bar(stat = "identity")  +
  theme(
    axis.text.x = element_text(angle = 90, hjust = .95, size = 7)
  ) +
  facet_grid(rows = vars(plate), cols = vars(replicate), scales = "free", space = "free")
```

    ## Joining with `by = join_by(ASV)`

    ## Warning in min(x): no non-missing arguments to min; returning Inf

    ## Warning in max(x): no non-missing arguments to max; returning -Inf

    ## Warning in min(x): no non-missing arguments to min; returning Inf

    ## Warning in max(x): no non-missing arguments to max; returning -Inf

    ## Warning in min(x): no non-missing arguments to min; returning Inf

    ## Warning in max(x): no non-missing arguments to max; returning -Inf

![](fecal-mifish-rerun_files/figure-gfm/mock-comm-species-in-samples-1.png)<!-- -->

Looking at the plate effect - clearly, plate2 has a lot more
contamination from the mock community species. I wonder if I drop that
replicate and then filter out the small number of reads for species that
are almost certainly contamination in the other plates, how clean will
the data be?

Go through the previous filtering steps from the decontamination Rmd,
but then drop the second plate.

# account for likely contaminants

- tag-jumping
- negative PCR controls
- field negatives

## Step 1. Account for tag-jumping by using the positive controls

subtract the proportion of reads that jumped into the positive control
samples from each environmental sample remove plate 2 early on!

``` r
# on a per-plate basis, what % of each ASV should be subtracted from the samples?
asv_prop_df <- sample_df %>%
  filter(plate != "plate2") %>%
  group_by(sample) %>%
  mutate(total_reads = sum(reads)) %>%
  mutate(asv_prop = reads/total_reads)
```

``` r
# based on asvs in the PC
asv_prop_to_remove <- asv_prop_df %>%
  filter(ablg == "PC") %>%
  ungroup() %>%
  select(plate, ASV, asv_prop) %>%
  rename(prop_to_subtract = asv_prop)
```

``` r
pc_filtered_sample_df <- asv_prop_df %>%
  left_join(., asv_prop_to_remove) %>%
  mutate(new_asv_prop = ifelse(!is.na(prop_to_subtract), asv_prop-prop_to_subtract, asv_prop)) %>%
  mutate(new_asv_prop = ifelse(new_asv_prop < 0, 0, new_asv_prop)) %>% # remove negative numbers
  #filter(new_asv_prop > 0) %>%
  mutate(reads_removed = prop_to_subtract*total_reads) %>%
  select(-prop_to_subtract, -asv_prop)
```

    ## Joining with `by = join_by(plate, ASV)`

``` r
pc_filtered_sample_df
```

    ## # A tibble: 1,685 × 9
    ## # Groups:   sample [192]
    ##    sample          ablg   plate  replicate ASV   reads total_reads new_asv_prop
    ##    <chr>           <chr>  <chr>  <chr>     <chr> <dbl>       <dbl>        <dbl>
    ##  1 e03719-plate1-a e03719 plate1 a         ASV1  34197       41293     0.809   
    ##  2 e03719-plate1-a e03719 plate1 a         ASV3    646       41293     0.0137  
    ##  3 e03719-plate1-a e03719 plate1 a         ASV6    322       41293     0.00780 
    ##  4 e03719-plate1-a e03719 plate1 a         ASV8      9       41293     0.000218
    ##  5 e03719-plate1-a e03719 plate1 a         ASV27  5937       41293     0.144   
    ##  6 e03719-plate1-a e03719 plate1 a         ASV40   118       41293     0.00286 
    ##  7 e03719-plate1-a e03719 plate1 a         ASV65    64       41293     0.00155 
    ##  8 e03719-plate1-b e03719 plate1 b         ASV1  34133       36132     0.926   
    ##  9 e03719-plate1-b e03719 plate1 b         ASV3    783       36132     0.0198  
    ## 10 e03719-plate1-b e03719 plate1 b         ASV6    344       36132     0.00952 
    ## # ℹ 1,675 more rows
    ## # ℹ 1 more variable: reads_removed <dbl>

## Step 2. Account for contaminants in positive and negative controls

next we will remove ASVs that only occur in controls and not in
environmental samples.

number of reads

``` r
reads_per_type_ASV <- pc_filtered_sample_df %>%
  left_join(., sample_metadata, by = c("ablg" = "extraction_ID")) %>% 
  mutate(sample_type = ifelse(is.na(sample_type) & ablg == "NC", "pcr_blank", sample_type)) %>%
  mutate(sample_type = ifelse(is.na(sample_type) & ablg == "PC", "positive_control", sample_type)) %>%
  group_by(ASV, sample_type) %>%
  summarize(TotalReadsPerASV = sum(reads, na.rm = TRUE)) %>%
  arrange(ASV)
```

    ## `summarise()` has regrouped the output.
    ## ℹ Summaries were computed grouped by ASV and sample_type.
    ## ℹ Output is grouped by ASV.
    ## ℹ Use `summarise(.groups = "drop_last")` to silence this message.
    ## ℹ Use `summarise(.by = c(ASV, sample_type))` for per-operation grouping
    ##   (`?dplyr::dplyr_by`) instead.

what ASVs have no reads in samples, but reads in the controls?

``` r
not_in_samples <- reads_per_type_ASV %>%
  pivot_wider(names_from = "sample_type", values_from = c("TotalReadsPerASV")) %>%
  filter(is.na(sample)) %>% # here, Kim had a numeric, but mine are NA
  replace(is.na(.), 0)

not_in_samples
```

    ## # A tibble: 46 × 6
    ## # Groups:   ASV [46]
    ##    ASV    extraction_blank field_blank pcr_blank positive_control sample
    ##    <chr>             <dbl>       <dbl>     <dbl>            <dbl>  <dbl>
    ##  1 ASV128                0           0         0              148      0
    ##  2 ASV133              298           0         0                0      0
    ##  3 ASV141              278           0         0                0      0
    ##  4 ASV164              225           0         0                0      0
    ##  5 ASV175              218           0         0                0      0
    ##  6 ASV184              201           0         0                0      0
    ##  7 ASV188              194           0         0                0      0
    ##  8 ASV201                0           0       176                0      0
    ##  9 ASV219              163           0         0                0      0
    ## 10 ASV230              153           0         0                0      0
    ## # ℹ 36 more rows

what ASVs do have reads in samples, but more reads in the controls?

``` r
more_in_pcr_blanks <- reads_per_type_ASV %>%
  pivot_wider(names_from = "sample_type", values_from = c("TotalReadsPerASV")) %>%
  filter(sample > 1) %>%
  filter(pcr_blank > sample)
head(more_in_pcr_blanks)
```

    ## # A tibble: 2 × 6
    ## # Groups:   ASV [2]
    ##   ASV   extraction_blank field_blank pcr_blank positive_control sample
    ##   <chr>            <dbl>       <dbl>     <dbl>            <dbl>  <dbl>
    ## 1 ASV34               NA          NA       870               NA    185
    ## 2 ASV35               NA          NA      6216               NA    577

``` r
more_in_extraction_blanks <- reads_per_type_ASV %>%
  pivot_wider(names_from = "sample_type", values_from = c("TotalReadsPerASV")) %>%
  filter(sample > 1) %>%
  filter(extraction_blank > sample)
head(more_in_extraction_blanks)
```

    ## # A tibble: 6 × 6
    ## # Groups:   ASV [6]
    ##   ASV    extraction_blank field_blank pcr_blank positive_control sample
    ##   <chr>             <dbl>       <dbl>     <dbl>            <dbl>  <dbl>
    ## 1 ASV110               97          NA        NA               NA     14
    ## 2 ASV23              9436          NA        NA               NA   1129
    ## 3 ASV24              8217        2404        NA               NA    338
    ## 4 ASV29              3762          NA        NA               NA   1445
    ## 5 ASV38              1145          NA        NA               NA    274
    ## 6 ASV48              3139          NA        NA               NA     10

``` r
more_in_pc_blanks <- reads_per_type_ASV %>%
  pivot_wider(names_from = "sample_type", values_from = c("TotalReadsPerASV")) %>%
  filter(sample > 1) %>%
  filter(positive_control > sample)
head(more_in_pc_blanks)
```

    ## # A tibble: 1 × 6
    ## # Groups:   ASV [1]
    ##   ASV   extraction_blank field_blank pcr_blank positive_control sample
    ##   <chr>            <dbl>       <dbl>     <dbl>            <dbl>  <dbl>
    ## 1 ASV16               NA          NA        NA            43888    505

``` r
more_in_fb_blanks <- reads_per_type_ASV %>%
  pivot_wider(names_from = "sample_type", values_from = c("TotalReadsPerASV")) %>%
  filter(sample > 1) %>%
  filter(field_blank > sample)
head(more_in_fb_blanks)
```

    ## # A tibble: 3 × 6
    ## # Groups:   ASV [3]
    ##   ASV   extraction_blank field_blank pcr_blank positive_control sample
    ##   <chr>            <dbl>       <dbl>     <dbl>            <dbl>  <dbl>
    ## 1 ASV24             8217        2404        NA               NA    338
    ## 2 ASV32               NA        1623        NA               NA    178
    ## 3 ASV58               15         516        19               NA    165

remove these from the asv table

``` r
asv_table_filter2 <- pc_filtered_sample_df %>%
  filter(!ASV %in% not_in_samples$ASV) %>%
  select(-reads_removed, -total_reads, -new_asv_prop)
 # filter(!ASV %in% more_in_pcr_blanks$ASV) %>%
  #filter(!ASV %in% more_in_extraction_blanks$ASV) %>%
  #filter(!ASV %in% more_in_fb_blanks$ASV)

# Let's stick with ASVs that are just in the controls for filtering
```

## Step 3. Remove ASVs without taxonomic ID

now lets see how many of these ASVs have taxonomic IDs (these are not
final tax ids)

``` r
combined_df <- asv_table_filter2 %>%
  left_join(., collapsed_taxonomy) 
```

    ## Joining with `by = join_by(ASV)`

``` r
combined_df_noNA <- combined_df %>%
  filter(!is.na(taxon)) 

combined_df_noNA %>%
  group_by(taxon) %>%
  summarise(sum(reads))
```

    ## # A tibble: 42 × 2
    ##    taxon                   `sum(reads)`
    ##    <chr>                          <dbl>
    ##  1 Ammodytes personatus             510
    ##  2 Anoplarchus                        1
    ##  3 Artedius lateralis               118
    ##  4 Atheresthes                       42
    ##  5 Bathymaster                      325
    ##  6 Blepsias                         108
    ##  7 Blepsias cirrhosus              1751
    ##  8 Callorhinus ursinus          4480879
    ##  9 Citharichthys stigmaeus          185
    ## 10 Clinocottus acuticeps            116
    ## # ℹ 32 more rows

``` r
clean_df_filtered <- combined_df_noNA %>%
  left_join(., sample_metadata, by = c("ablg" = "extraction_ID")) %>%
  filter(plate != "plate2") %>%
  filter(sample_type == "sample") %>%
  filter(!taxon %in% c("Acipenser fulvescens", "Acipenser", "Callorhinus ursinus", "Eumetopias jubatus")) %>%
  group_by(sample, taxon) %>%
  mutate(taxon_reads = sum(reads)) %>%
  select(-ASV, -reads) %>%
  unique() %>%
  ungroup() %>%
  group_by(sample) %>%
  mutate(total_reads = sum(taxon_reads)) %>%
  select(sample, ablg, plate, replicate, taxon_reads, taxon, total_reads, everything()) %>%
  mutate(prop_taxon = taxon_reads/total_reads)
  

clean_df_filtered %>%
  ggplot(aes(x = ablg, y = prop_taxon, fill = taxon)) +
  geom_bar(stat = "identity") +
  facet_grid(cols = vars(replicate), rows = vars(plate)) +
  theme_minimal() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 90)
  ) 
```

![](fecal-mifish-rerun_files/figure-gfm/filter-controls-analyze-samples-1.png)<!-- -->

``` r
clean_df_filtered %>%
  group_by(taxon) %>%
  summarise(sum(taxon_reads)) %>%
  ggplot(aes(x = reorder(taxon, `sum(taxon_reads)`), y = `sum(taxon_reads)`)) +
  geom_bar(stat = "identity") +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 0.95)
  )
```

![](fecal-mifish-rerun_files/figure-gfm/check-on-contamination-with-plate2-removed-1.png)<!-- -->

From this list, we definitely can remove the mock community species that
are clearly wrong.

``` r
# remove obvious species and then check replicates for Sebastes and Gadus
clean_df <- clean_df_filtered %>%
  filter(!taxon %in% c("Ammodytes personatus", "Cymatogaster aggregata", "Lepidopsetta", "Leptocottus armatus", "Lumpenus sagitta", "Ophiodon elongatus", "Pholis laeta", "Syngnathus leptorhynchus", "Sebastes", "Ammodytes hexapterus")) %>%
  group_by(sample) %>%
  mutate(total_reads = sum(taxon_reads)) %>%
  select(sample, ablg, plate, replicate, taxon_reads, taxon, total_reads, everything()) %>%
  mutate(prop_taxon = taxon_reads/total_reads) 

clean_df %>%
  ggplot(aes(x = ablg, y = prop_taxon, fill = reorder(taxon, -prop_taxon))) +
  geom_bar(stat = "identity") +
  facet_grid(rows = vars(plate), cols = vars(replicate), space = "free", scales = "free") +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 0.95),
    legend.position = "bottom"
  ) +
  scale_y_continuous(expand = c(0,0), breaks = c(0.25, 0.75)) +
  labs(fill = "",
       y = "read proportion",
       x = "sample")
```

![](fecal-mifish-rerun_files/figure-gfm/remove-eelgrass-species-due-to-contamination-1.png)<!-- -->

``` r
ggsave("pdf_outputs/rerun_decon_fecal_data.pdf", width = 10, height = 8)
```

There are still species in that mix that probably should be removed…

``` r
clean_df %>%
  filter(!taxon %in% c("Leuroglossus schmidti", "Gadus chalcogrammus", "Pleurogrammus monopterygius")) %>%
  filter(!str_detect(taxon, "Oncorhynchus")) %>%
  ungroup() %>%
  select(taxon) %>%
  unique() %>%
  inner_join(., mocks, by = c("taxon" = "Scientific name")) %>% # What are the read counts associated with those species?
  select(taxon) %>%
  left_join(., clean_df) %>%
  select(taxon, prop_taxon, sample, everything()) %>%
  # how many of these have > 2% of reads?
  filter(prop_taxon > 0.02)
```

    ## Joining with `by = join_by(taxon)`

    ## # A tibble: 10 × 41
    ##    taxon         prop_taxon sample ablg  plate replicate taxon_reads total_reads
    ##    <chr>              <dbl> <chr>  <chr> <chr> <chr>           <dbl>       <dbl>
    ##  1 Gadus macroc…     0.138  e0375… e037… plat… a                  91         659
    ##  2 Clupea palla…     0.0228 e0372… e037… plat… b                 150        6580
    ##  3 Clupea palla…     0.0822 e0373… e037… plat… a                 367        4465
    ##  4 Clupea palla…     0.230  e0374… e037… plat… a                  40         174
    ##  5 Clupea palla…     0.0731 e0375… e037… plat… b                 196        2680
    ##  6 Gasterosteus…     0.0288 e0374… e037… plat… a                 848       29406
    ##  7 Gasterosteus…     0.0252 e0374… e037… plat… b                 541       21508
    ##  8 Gasterosteus…     0.0220 e0374… e037… plat… a                 324       14714
    ##  9 Gasterosteus…     0.0333 e0374… e037… plat… b                 451       13550
    ## 10 Gasterosteus…     0.0231 e0374… e037… plat… a                  88        3808
    ## # ℹ 33 more variables: taxonomic_level <chr>, alternative_ID <chr>,
    ## #   source <chr>, collection_year <dbl>, collection_month <dbl>,
    ## #   collection_day <dbl>, location1 <chr>, location2 <chr>, location3 <lgl>,
    ## #   longitude <lgl>, latitude <lgl>, sample_type <chr>, depth <lgl>,
    ## #   sample_volume_liters <lgl>, sample_collect_device <lgl>, filter_type <lgl>,
    ## #   filter_size_micrometer <lgl>, filter_preservation <chr>,
    ## #   preservation_volume_milliliters <lgl>, time_of_day <lgl>, project <chr>, …

Seems like we could safely ditch all of them.

``` r
mock_spp_to_remove <- clean_df %>%
  filter(!taxon %in% c("Leuroglossus schmidti", "Gadus chalcogrammus", "Pleurogrammus monopterygius")) %>%
  filter(!str_detect(taxon, "Oncorhynchus")) %>%
  ungroup() %>%
  select(taxon) %>%
  unique() %>%
  inner_join(., mocks, by = c("taxon" = "Scientific name"))

scats_wo_mock_spp <- clean_df %>%
  anti_join(., mock_spp_to_remove)
```

    ## Joining with `by = join_by(taxon)`

``` r
mock_genera <- mocks %>%
  separate(`Scientific name`, into = c("genus", "species")) 

mock_genera_to_remove <- scats_wo_mock_spp %>%
  separate(taxon, into = c("genus", "species")) %>%
  inner_join(., mock_genera, by = "genus") %>%
  filter(!genus %in% c("Oncorhynchus", "Gadus")) %>%
  ungroup() %>%
  select(genus) %>%
  unique()
```

    ## Warning: Expected 2 pieces. Missing pieces filled with `NA` in 139 rows [11, 12, 15, 18,
    ## 19, 26, 29, 30, 34, 38, 46, 48, 84, 89, 91, 92, 96, 103, 111, 114, ...].

    ## Warning in inner_join(., mock_genera, by = "genus"): Detected an unexpected many-to-many relationship between `x` and `y`.
    ## ℹ Row 2 of `x` matches multiple rows in `y`.
    ## ℹ Row 12 of `y` matches multiple rows in `x`.
    ## ℹ If a many-to-many relationship is expected, set `relationship =
    ##   "many-to-many"` to silence this warning.

Easy to remove these two genera… also with very few reads.

``` r
# post filtering, how do things look?
test_dataset <- scats_wo_mock_spp %>%
  anti_join(., mock_genera_to_remove, by = c("taxon" = "genus")) %>%
  filter(prop_taxon > 0.05)  %>% # minimum 5% reads
  filter(taxon != "Enophrys bison")

test_dataset %>%
  group_by(taxon) %>%
  summarise(sum(taxon_reads)) %>%
  ggplot(aes(x = reorder(taxon, `sum(taxon_reads)`), y = `sum(taxon_reads)`)) +
  geom_bar(stat = "identity") +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 0.95)
  )
```

![](fecal-mifish-rerun_files/figure-gfm/unnamed-chunk-31-1.png)<!-- -->

Although this isn’t in the mock community, it also seems like an
incorrect ID…

``` r
mocks %>%
  filter(`Scientific name` == "Enophrys bison")
```

    ## # A tibble: 0 × 16
    ## # ℹ 16 variables: Scientific name <chr>, Common name <chr>, COM1 <dbl>,
    ## #   COM2 <dbl>, COM3 <dbl>, COM4 <dbl>, COM5 <dbl>, COM6 <dbl>, COM7 <dbl>,
    ## #   COM8 <dbl>, COM9 <dbl>, COM10 <dbl>, sum <dbl>, proportion <dbl>,
    ## #   total reads <dbl>, ...16 <chr>

``` r
test_dataset %>%
   ggplot(aes(x = ablg, y = prop_taxon, fill = taxon)) +
  geom_bar(stat = "identity")  +
  theme(
    axis.text.x = element_text(angle = 90, hjust = .95, size = 7)
  ) +
  facet_grid(rows = vars(plate), cols = vars(replicate), scales = "free", space = "free")
```

![](fecal-mifish-rerun_files/figure-gfm/unnamed-chunk-33-1.png)<!-- -->
One question about Stenobrachius: do I always see both in the same
samples?

``` r
check_nannochir <- taxon_df %>%
  filter(str_detect(genus, "Stenobrachius")) %>%
  select(ASV, perc_id, species) %>%
  slice_max(order_by = perc_id) %>%
  arrange(ASV) %>%
  filter(species == "Stenobrachius nannochir")
```

Of those, only ASV38 looks particularly compelling.

``` r
sample_df %>%
  inner_join(., check_nannochir, by = "ASV")
```

    ## # A tibble: 48 × 8
    ##    sample          ablg   plate  replicate ASV    reads perc_id species         
    ##    <chr>           <chr>  <chr>  <chr>     <chr>  <dbl>   <dbl> <chr>           
    ##  1 e03719-plate2-a e03719 plate2 a         ASV746    20    98.8 Stenobrachius n…
    ##  2 e03719-plate2-b e03719 plate2 b         ASV38     96   100   Stenobrachius n…
    ##  3 e03720-plate2-a e03720 plate2 a         ASV38     36   100   Stenobrachius n…
    ##  4 e03720-plate2-b e03720 plate2 b         ASV38     64   100   Stenobrachius n…
    ##  5 e03720-plate3-b e03720 plate3 b         ASV38     49   100   Stenobrachius n…
    ##  6 e03721-plate2-a e03721 plate2 a         ASV38     23   100   Stenobrachius n…
    ##  7 e03721-plate2-b e03721 plate2 b         ASV38    180   100   Stenobrachius n…
    ##  8 e03722-plate2-a e03722 plate2 a         ASV670    28    99.4 Stenobrachius n…
    ##  9 e03724-plate2-a e03724 plate2 a         ASV38     39   100   Stenobrachius n…
    ## 10 e03724-plate2-b e03724 plate2 b         ASV38     34   100   Stenobrachius n…
    ## # ℹ 38 more rows

Whereas, in comparison:

``` r
test_dataset %>%
  filter(taxon == "Stenobrachius nannochir")
```

    ## # A tibble: 2 × 41
    ## # Groups:   sample [2]
    ##   sample     ablg  plate replicate taxon_reads taxon total_reads taxonomic_level
    ##   <chr>      <chr> <chr> <chr>           <dbl> <chr>       <dbl> <chr>          
    ## 1 e03720-pl… e037… plat… b                  49 Sten…         669 species        
    ## 2 e03732-pl… e037… plat… b                 101 Sten…         446 species        
    ## # ℹ 33 more variables: alternative_ID <chr>, source <chr>,
    ## #   collection_year <dbl>, collection_month <dbl>, collection_day <dbl>,
    ## #   location1 <chr>, location2 <chr>, location3 <lgl>, longitude <lgl>,
    ## #   latitude <lgl>, sample_type <chr>, depth <lgl>, sample_volume_liters <lgl>,
    ## #   sample_collect_device <lgl>, filter_type <lgl>,
    ## #   filter_size_micrometer <lgl>, filter_preservation <chr>,
    ## #   preservation_volume_milliliters <lgl>, time_of_day <lgl>, project <chr>, …

``` r
test_dataset %>%
  filter(taxon == "Stenobrachius leucopsarus")
```

    ## # A tibble: 3 × 41
    ## # Groups:   sample [3]
    ##   sample     ablg  plate replicate taxon_reads taxon total_reads taxonomic_level
    ##   <chr>      <chr> <chr> <chr>           <dbl> <chr>       <dbl> <chr>          
    ## 1 e03720-pl… e037… plat… b                  45 Sten…         669 species        
    ## 2 e03752-pl… e037… plat… b                 397 Sten…        2680 species        
    ## 3 e03757-pl… e037… plat… a                 267 Sten…         659 species        
    ## # ℹ 33 more variables: alternative_ID <chr>, source <chr>,
    ## #   collection_year <dbl>, collection_month <dbl>, collection_day <dbl>,
    ## #   location1 <chr>, location2 <chr>, location3 <lgl>, longitude <lgl>,
    ## #   latitude <lgl>, sample_type <chr>, depth <lgl>, sample_volume_liters <lgl>,
    ## #   sample_collect_device <lgl>, filter_type <lgl>,
    ## #   filter_size_micrometer <lgl>, filter_preservation <chr>,
    ## #   preservation_volume_milliliters <lgl>, time_of_day <lgl>, project <chr>, …

It doesn’t look overtly not-real.

Let’s move forward with this dataset.

``` r
filtered_fecal_dataset <- test_dataset %>%
  rename(plate_replicate = plate, extraction_replicate = replicate) %>%
  select(alternative_ID, ablg, everything()) %>%
  ungroup() %>%
  select(-total_reads, -sample, -prop_taxon)

filtered_fecal_dataset %>%
  ggplot(aes(x = alternative_ID, y = reorder(taxon, taxon_reads))) +
  geom_tile() +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 0.9)
  ) +
  labs(x = "sample ID",
       y = "prey taxon")
```

![](fecal-mifish-rerun_files/figure-gfm/unnamed-chunk-37-1.png)<!-- -->

How many total prey reads per sample in this dataframe?

``` r
prey_reads <- filtered_fecal_dataset %>%
  group_by(ablg, plate_replicate, extraction_replicate) %>%
  mutate(total_reads = sum(taxon_reads)) %>%
  select(ablg, total_reads) %>%
  unique() 
```

    ## Adding missing grouping variables: `plate_replicate`, `extraction_replicate`

``` r
prey_reads %>%
  ggplot(aes(x = reorder(ablg, total_reads), y = total_reads)) +
  geom_bar(stat = "identity") +
  facet_grid(rows = vars(plate_replicate), cols = vars(extraction_replicate)) +
  theme(
    axis.text.x = element_text(angle = 90)
  )
```

![](fecal-mifish-rerun_files/figure-gfm/unnamed-chunk-38-1.png)<!-- -->

``` r
prey_reads %>%
  left_join(., sample_metadata, by = c("ablg" = "extraction_ID")) %>%
  group_by(source) %>%
  summarise(mean_prey_reads = mean(total_reads))
```

    ## # A tibble: 2 × 2
    ##   source      mean_prey_reads
    ##   <chr>                 <dbl>
    ## 1 fecal loop            9013.
    ## 2 scat matrix           8024.

Interesting! On average, fecal loops have more prey reads than scats
(possibly due to degradation?)

``` r
prey_reads %>%
  left_join(., sample_metadata, by = c("ablg" = "extraction_ID")) %>%
  group_by(source) %>%
  ggplot(aes(x = reorder(ablg, total_reads), y = total_reads, fill = extraction_replicate)) +
  geom_bar(stat = "identity") +
  facet_grid(rows = vars(plate_replicate), cols = vars(source), scales = "free", space = "free") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90)
  )
```

![](fecal-mifish-rerun_files/figure-gfm/plot-the-distribution-of-prey-reads-by-fecal-loop-vs-scat-1.png)<!-- -->
How many reads are the lowest ones in that plot?

``` r
prey_reads %>%
  left_join(., sample_metadata, by = c("ablg" = "extraction_ID")) %>%
  group_by(source) %>%
  filter(total_reads < 1000) %>%
  ggplot(aes(x = reorder(ablg, total_reads), y = total_reads, fill = extraction_replicate)) +
  geom_bar(stat = "identity") +
  facet_grid(rows = vars(plate_replicate), cols = vars(source), scales = "free", space = "free") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90)
  )
```

![](fecal-mifish-rerun_files/figure-gfm/unnamed-chunk-39-1.png)<!-- -->
Another question is whether the prey composition of these low-read depth
samples are qualitatively different than the high-read depth samples?

``` r
prey_reads %>%
  left_join(., sample_metadata, by = c("ablg" = "extraction_ID")) %>%
  group_by(source) %>%
  filter(total_reads < 1000) %>%
  select(ablg, alternative_ID, extraction_replicate, plate_replicate, source, total_reads) %>%
  inner_join(., filtered_fecal_dataset) %>%
  ggplot(aes(x = reorder(alternative_ID, total_reads), y = taxon_reads, fill = taxon)) +
  geom_bar(stat = "identity") +
  facet_grid(rows = vars(plate_replicate), cols = vars(extraction_replicate), scales = "free", space = "free") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90)
  ) +
  labs(x = "sample")
```

    ## Joining with `by = join_by(ablg, alternative_ID, extraction_replicate,
    ## plate_replicate, source)`

![](fecal-mifish-rerun_files/figure-gfm/composition-of-low-read-depth-samples-1.png)<!-- -->
Those replicates are fairly heterogenenous. We could even use
Bray-Curtis to evaluate how similar/dissimilar they are if we wanted.

``` r
prey_reads_meta <- prey_reads %>%
  left_join(., sample_metadata, by = c("ablg" = "extraction_ID")) %>%
  group_by(source) 

prey_reads_meta %>%
  filter(total_reads > 1000) %>%
  select(ablg, alternative_ID, extraction_replicate, plate_replicate, source, total_reads) %>%
  inner_join(., filtered_fecal_dataset)  %>%
  ggplot(aes(x = reorder(alternative_ID, total_reads), y = taxon_reads, fill = taxon)) +
  geom_bar(stat = "identity") +
  facet_grid(rows = vars(plate_replicate), cols = vars(extraction_replicate), scales = "free", space = "free") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90)
  ) +
  labs(x = "sample")
```

    ## Joining with `by = join_by(ablg, alternative_ID, extraction_replicate,
    ## plate_replicate, source)`

![](fecal-mifish-rerun_files/figure-gfm/composition-of-high-read-depth-samples-1.png)<!-- -->
It makes me a little skeptical that the overall richness for all samples
with higher read depth is lower than the richness for samples with low
read depth. Intuitively, the reverse should be true because there are
more total samples with high read depths (34) vs. low read depths (12).

Bray-Curtis for all samples:

``` r
library(vegan)
```

    ## Loading required package: permute

``` r
# format the df for bray-curtis
bc_df <- prey_reads %>%
  left_join(., sample_metadata, by = c("ablg" = "extraction_ID")) %>%
  select(ablg, alternative_ID, extraction_replicate, plate_replicate, source, total_reads) %>%
  inner_join(., filtered_fecal_dataset) %>%
  ungroup() %>%
  select(alternative_ID, extraction_replicate, plate_replicate, taxon, taxon_reads) %>%
  unite(sample, alternative_ID, extraction_replicate, plate_replicate, sep = "_") %>%
  pivot_wider(names_from = taxon, values_from = taxon_reads) %>%
  mutate(across(where(is.numeric), ~replace(., is.na(.), 0))) # switch NAs to zeros
```

    ## Joining with `by = join_by(ablg, alternative_ID, extraction_replicate,
    ## plate_replicate, source)`

``` r
# remove sample ids because only numeric columns are accepted.
rownames(bc_df) <- bc_df$sample
```

    ## Warning: Setting row names on a tibble is deprecated.

``` r
bc_matrix <- vegdist(bc_df[, -1], method = "bray")

# Convert dist object to a square matrix
bc_mat <- as.matrix(bc_matrix)

# Assign your site IDs to both rows and columns
rownames(bc_mat) <- bc_df$sample
colnames(bc_mat) <- bc_df$sample
```

``` r
# Convert the upper triangle of your labeled matrix to a 3-column dataframe
# (Removes self-comparisons on the diagonal and duplicate mirror pairs)
bc_long <- as.data.frame(as.table(bc_mat))
colnames(bc_long) <- c("sample1", "sample2", "Bray_Curtis")

# Keep only unique pairs (removes SiteA vs SiteA and duplicate SiteB vs SiteA)
bc_long <- bc_long[upper.tri(bc_mat), ]

bc_filtered_df <- bc_long %>%
  separate(sample1, into = c("alternative_ID1", "extraction_replicate1", "plate_replicate1"), sep = "_", remove = F) %>%
  separate(sample2, into = c("alternative_ID2", "extraction_replicate2", "plate_replicate2"), sep = "_", remove = F) %>%
  filter(alternative_ID1 == alternative_ID2)
```

``` r
dissim_samples <- bc_filtered_df %>%
  filter(Bray_Curtis > 0.5) %>%
  select(alternative_ID1) %>%
  unique() %>%
  rename(alternative_ID = alternative_ID1)
  
dissim_samples %>%
  left_join(prey_reads_meta) %>%
  select(ablg, alternative_ID, extraction_replicate, plate_replicate, source, total_reads) %>%
  inner_join(., filtered_fecal_dataset)  %>%
  ggplot(aes(x = reorder(alternative_ID, total_reads), y = taxon_reads, fill = taxon)) +
  geom_bar(stat = "identity") +
  geom_hline(yintercept = 1000, linetype = "dashed", color = "red") +
  facet_grid(rows = vars(plate_replicate), cols = vars(extraction_replicate), scales = "free", space = "free") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0.9)
  ) +
  labs(x = "sample")
```

    ## Joining with `by = join_by(alternative_ID)`
    ## Joining with `by = join_by(ablg, alternative_ID, extraction_replicate,
    ## plate_replicate, source)`

![](fecal-mifish-rerun_files/figure-gfm/dissimilar-sample-replicates-1.png)<!-- -->
There are 18 samples with Bray-Curtis dissimilarity \> 0.5

Seems like a disproportionate number are the low read depth samples.

``` r
# without 1000 read-depth threshold!
filtered_fecal_dataset %>%
  write_csv("csv_outputs/NFS_filtered_fecal_dataset_2023_rerun.csv")
```

``` r
#df <- read_csv("csv_outputs/NFS_filtered_fecal_dataset_2023_rerun.csv")
```

``` r
palette_14 <- c(
  "#E69F00",  # orange
  "#56B4E9",  # sky blue
  "#009E73",  # bluish green
  "#F0E442",  # yellow
  "#0072B2",  # blue
  "#D55E00",  # vermillion
  "#CC79A7",  # reddish purple
  "#000000",  # black
  "#999999",  # gray
  "#882255",  # wine
  "#44AA99",  # teal
  "#DDCC77",  # sand
  "#117733",  # dark green
  "#332288"   # indigo
)
```

``` r
filtered_fecal_dataset %>%
  # group_by(alternative_ID, taxon) %>%
  # mutate(prop_sample_reads = mean(taxon_reads)) %>%
  ggplot(aes(x = alternative_ID, y = taxon_reads, fill = reorder(taxon, -taxon_reads))) +
  geom_bar(stat = "identity")  +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = .95, size = 7)
  ) +
  facet_grid(rows = vars(plate_replicate), cols = vars(extraction_replicate), scales = "free", space = "free") +
  scale_fill_manual(values = palette_14) +
  labs(fill = "prey species",
       x = "sample",
       y = "sequencing reads")
```

![](fecal-mifish-rerun_files/figure-gfm/unnamed-chunk-44-1.png)<!-- -->

``` r
ggsave("pdf_outputs/bogo_fecal_mifish_rerun.png", width = 10, height = 5)
```

In general, good stats to report would be mean number of taxa per sample
(fecal loop vs. scat), diversity/richness, anything else?

\*\*double check Engraulis mordax – nothing close in the mock
communities.

``` r
filtered_fecal_dataset %>%
  #filter(taxon == "Engraulis mordax")
  filter(alternative_ID == "AN009RY") %>%
  group_by(extraction_replicate, plate_replicate) %>%
  mutate(replicate_reads = sum(taxon_reads)) %>%
  mutate(taxon_prop = taxon_reads/replicate_reads) %>%
  select(alternative_ID, plate_replicate, extraction_replicate, taxon, replicate_reads, taxon_prop) %>%
  ggplot(aes(x = alternative_ID, y = taxon_prop, fill = reorder(taxon, -taxon_prop))) +
  geom_bar(stat = "identity")  +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = .95, size = 7)
  ) +
  facet_grid(rows = vars(plate_replicate), cols = vars(extraction_replicate), scales = "free", space = "free") +
  scale_fill_manual(values = palette_14) +
  labs(fill = "prey species",
       x = "sample",
       y = "sequencing reads")
```

![](fecal-mifish-rerun_files/figure-gfm/unnamed-chunk-45-1.png)<!-- -->
I don’t like that it only shows up in one out of 4 replicates.

``` r
filtered_fecal_dataset %>%
  #filter(taxon == "Engraulis mordax")
  filter(alternative_ID == "AN009RY") %>%
  group_by(extraction_replicate, plate_replicate) %>%
  mutate(replicate_reads = sum(taxon_reads)) %>%
  mutate(taxon_prop = taxon_reads/replicate_reads) %>%
  ggplot(aes(x = alternative_ID, y = taxon_reads, fill = reorder(taxon, -taxon_prop))) +
  geom_bar(stat = "identity")  +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = .95, size = 7)
  ) +
  facet_grid(rows = vars(plate_replicate), cols = vars(extraction_replicate), scales = "free", space = "free") +
  scale_fill_manual(values = palette_14) +
  labs(fill = "prey species",
       x = "sample",
       y = "sequencing reads")
```

![](fecal-mifish-rerun_files/figure-gfm/unnamed-chunk-46-1.png)<!-- -->

In comparison, what do the other fecal loops look like, read-wise?

``` r
filtered_fecal_dataset %>%
  #filter(taxon == "Engraulis mordax")
  filter(source == "fecal loop") %>%
  group_by(alternative_ID, extraction_replicate, plate_replicate) %>%
  mutate(replicate_reads = sum(taxon_reads)) %>%
  mutate(taxon_prop = taxon_reads/replicate_reads) %>%
  ungroup() %>%
  filter(replicate_reads > 1000) %>%
  ggplot(aes(x = alternative_ID, y = taxon_reads, fill = reorder(taxon, -taxon_prop))) +
  geom_bar(stat = "identity")  +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = .95, size = 7)
  ) +
  facet_grid(rows = vars(plate_replicate), cols = vars(extraction_replicate), scales = "free", space = "free") +
  scale_fill_manual(values = palette_14) +
  labs(fill = "prey species",
       x = "sample",
       y = "sequencing reads")
```

![](fecal-mifish-rerun_files/figure-gfm/unnamed-chunk-47-1.png)<!-- -->

Ok, so using the \>1000 reads/replicate filter gets rid of that fecal
loop sample but doesn’t impact the other fecal loops.

Does it affect other samples?

``` r
filtered_fecal_dataset %>%
  group_by(alternative_ID, extraction_replicate, plate_replicate) %>%
  mutate(replicate_reads = sum(taxon_reads)) %>%
  mutate(taxon_prop = taxon_reads/replicate_reads) %>%
  ungroup() %>%
  filter(replicate_reads < 1000) %>%
  ggplot(aes(x = alternative_ID, y = taxon_reads, fill = reorder(taxon, -taxon_reads))) +
  geom_bar(stat = "identity")  +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = .95, size = 7)
  ) +
  facet_grid(rows = vars(plate_replicate), cols = vars(extraction_replicate), scales = "free", space = "free") +
  scale_fill_manual(values = palette_14) +
  labs(fill = "prey species",
       x = "sample",
       y = "sequencing reads",
       title = "samples with < 1000 reads per replicate")
```

![](fecal-mifish-rerun_files/figure-gfm/unnamed-chunk-48-1.png)<!-- -->

``` r
ggsave("pdf_outputs/bogo_fecal_mifish_samples_lessThan1000reads.png", width = 8, height = 5)
```

``` r
filtered_fecal_dataset %>%
  group_by(alternative_ID, extraction_replicate, plate_replicate) %>%
  mutate(replicate_reads = sum(taxon_reads)) %>%
  mutate(taxon_prop = taxon_reads/replicate_reads) %>%
  ungroup() %>%
  filter(replicate_reads > 1000) %>%
  ggplot(aes(x = alternative_ID, y = taxon_reads, fill = reorder(taxon, -taxon_reads))) +
  geom_bar(stat = "identity")  +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = .95, size = 7)
  ) +
  facet_grid(rows = vars(plate_replicate), cols = vars(extraction_replicate), scales = "free", space = "free") +
  scale_fill_manual(values = palette_14) +
  labs(fill = "prey species",
       x = "sample",
       y = "sequencing reads",
       title = "samples with > 1000 reads per replicate")
```

![](fecal-mifish-rerun_files/figure-gfm/unnamed-chunk-49-1.png)<!-- -->

``` r
ggsave("pdf_outputs/bogo_fecal_mifish_samples_moreThan1000reads.png", width = 11, height = 5)
```

Total number of samples if I use the \>1000 read/rep threshold:

``` r
filtered_fecal_dataset %>%
  group_by(alternative_ID, extraction_replicate, plate_replicate) %>%
  mutate(replicate_reads = sum(taxon_reads)) %>%
  mutate(taxon_prop = taxon_reads/replicate_reads) %>%
  ungroup() %>%
  filter(replicate_reads > 1000) %>%
  select(alternative_ID) %>%
  unique()
```

    ## # A tibble: 34 × 1
    ##    alternative_ID
    ##    <chr>         
    ##  1 AN008RY       
    ##  2 AN010RY       
    ##  3 AN011RY       
    ##  4 AN012RY       
    ##  5 AN013RY       
    ##  6 AN014RY       
    ##  7 AN015RY       
    ##  8 AN016RY       
    ##  9 AN017RY       
    ## 10 AN018RY       
    ## # ℹ 24 more rows

``` r
# how many samples drop out?
filtered_fecal_dataset %>%
  select(alternative_ID) %>%
  unique() 
```

    ## # A tibble: 43 × 1
    ##    alternative_ID
    ##    <chr>         
    ##  1 AN008RY       
    ##  2 AN009RY       
    ##  3 AN010RY       
    ##  4 AN011RY       
    ##  5 AN012RY       
    ##  6 AN013RY       
    ##  7 AN014RY       
    ##  8 AN015RY       
    ##  9 AN016RY       
    ## 10 AN017RY       
    ## # ℹ 33 more rows

``` r
43-34
```

    ## [1] 9

Alternatively, I could require a species to be seen in 2/4 replicates:

``` r
filtered_fecal_dataset %>%
  group_by(alternative_ID, taxon) %>%
  add_tally(name = "n_replicates") %>%
  filter(n_replicates > 1) %>%
  group_by(alternative_ID, extraction_replicate, plate_replicate) %>%
  mutate(replicate_reads = sum(taxon_reads)) %>%
  mutate(taxon_prop = taxon_reads/replicate_reads) %>%
  ungroup() %>%
  ggplot(aes(x = alternative_ID, y = taxon_reads, fill = reorder(taxon, -taxon_reads))) +
  geom_bar(stat = "identity")  +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = .95, size = 7)
  ) +
  facet_grid(rows = vars(plate_replicate), cols = vars(extraction_replicate), scales = "free", space = "free") +
  scale_fill_manual(values = palette_14) +
  labs(fill = "prey species",
       x = "sample",
       y = "sequencing reads",
       title = "taxa found in 2 or more replicates per sample")
```

![](fecal-mifish-rerun_files/figure-gfm/unnamed-chunk-52-1.png)<!-- -->

``` r
ggsave("pdf_outputs/bogo_fecal_mifish_samples_twoReplicates.png", width = 11, height = 5)
```

output dataframe:

``` r
filtered_fecal_dataset %>%
  group_by(alternative_ID, extraction_replicate, plate_replicate) %>%
  mutate(replicate_reads = sum(taxon_reads)) %>%
  mutate(taxon_prop = taxon_reads/replicate_reads) %>%
  ungroup() %>%
  filter(replicate_reads > 1000) %>%
  write_csv("csv_outputs/bogoslof_fecal_rerun_mifish_1000readDepthFilter_20261001.csv")
```
