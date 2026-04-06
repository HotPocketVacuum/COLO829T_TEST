# cram_coverage

Calculates per-base sequencing coverage statistics for each chromosome in a CRAM file.

# Objective

Given a CRAM file and a reference genome, compute per-base depth across all chromosomes
and report summary statistics, coverage breadth, and diagnostic plots.

# Software Requirements

- Python 3.10 or higher
- samtools 1.17 or higher
- numpy 1.23 or higher
- pandas 1.5 or higher
- matplotlib 3.6 or higher
- pytest 7.0 or higher
- Docker (if using the containerized workflow)

Install Python dependencies:

```
pip install numpy pandas matplotlib pytest
```

# Hardware Requirements

- RAM: 4 GB minimum, 16 GB recommended for large WGS files
- Disk: enough to hold the CRAM, reference, and output plots and TSV
- CPU: 4 cores recommended, set via --threads

# Usage

Run directly with Python:

```
python main.py -c sample.cram -r reference.fa -o output_dir/
```

Run with quality filters:

```
python main.py -c sample.cram -r reference.fa -o output_dir/ --min-mapq 20 --min-baseq 20 --threads 8
```

Run via Docker using the provided shell script:

```
chmod +x run.sh
./run.sh -c data/sample.cram -r data/reference.fa -o logs/
```

Run tests inside Docker:

```
docker run --rm cram_coverage:latest python3 -m pytest tests.py -v
```

# Input Files

- .cram - aligned reads file
- .cram.crai or .crai - CRAM index, generate with: samtools index sample.cram
- .fa or .fasta - reference genome
- .fai - reference index, generated automatically if missing

# Output Files

All outputs are written to the directory specified by --outdir.

- coverage_summary.tsv - per-chromosome statistics table
- run.log - full log of the pipeline run
- mean_depth_canonical.png - mean depth bar chart, canonical chromosomes
- mean_depth_random.png - mean depth bar chart, random contigs
- mean_depth_other.png - mean depth bar chart, unplaced and other contigs
- coverage_breadth_canonical.png - breadth at 1x 10x 20x 30x, canonical
- coverage_breadth_random.png - breadth at 1x 10x 20x 30x, random
- coverage_breadth_other.png - breadth at 1x 10x 20x 30x, other
- depth_distribution_canonical.png - mean and SD scatter with median, canonical
- depth_distribution_random.png - mean and SD scatter with median, random
- depth_distribution_other.png - mean and SD scatter with median, other
- chromosome_lengths_canonical.png - chromosome lengths in Mbp, canonical
- chromosome_lengths_random.png - chromosome lengths in Mbp, random
- chromosome_lengths_other.png - chromosome lengths in Mbp, other

Chromosomes are split into three groups across all plots:
- canonical - chr1 through chr22, chrX, chrY, chrM
- random - contigs with _random in the name
- other - chrUn contigs, chrEBV, and anything else

# TSV Column Definitions

- chromosome - chromosome or contig name from the CRAM header
- length_bp - number of reference positions evaluated
- mean_depth - average depth across all positions
- median_depth - median depth across all positions
- std_depth - standard deviation of depth
- min_depth - minimum depth observed
- max_depth - maximum depth observed
- pct_covered_1x - percent of bases with depth >= 1
- pct_covered_10x - percent of bases with depth >= 10
- pct_covered_20x - percent of bases with depth >= 20
- pct_covered_30x - percent of bases with depth >= 30

# Depth Calculation

Depth is computed using samtools depth with the following flags:

- -a - report all positions including zero coverage
- -r - restrict to one chromosome per call
- -Q - minimum mapping quality filter
- -q - minimum base quality filter
- --reference - required for CRAM decoding

The reference .fai index is required by samtools to decode the CRAM file.
If the .fai is not present it will be generated automatically via samtools faidx.

# Statistics

For each chromosome, the depth vector D of length L is computed from the samtools output.

Mean depth:
- sum of all depth values divided by L

Median depth:
- 50th percentile of D

Standard deviation:
- square root of the average squared deviation from the mean

Breadth of coverage at threshold t:
- number of positions with depth >= t, divided by L, times 100
- computed for t = 1, 10, 20, 30

# References

J. K. Bonfield, M. V. Mahoney, "Compression of FASTQ and SAM format sequencing data,"
PLOS ONE, vol. 8, no. 3, e59190, Mar. 2013. doi: 10.1371/journal.pone.0059190

P. Danecek et al., "Twelve years of SAMtools and BCFtools,"
GigaScience, vol. 10, no. 2, giab008, Feb. 2021. doi: 10.1093/gigascience/giab008

C. R. Harris et al., "Array programming with NumPy,"
Nature, vol. 585, pp. 357-362, Sep. 2020. doi: 10.1038/s41586-020-2649-2

W. McKinney, "Data structures for statistical computing in Python,"
Proc. 9th Python in Science Conf. (SciPy 2010), pp. 56-61, 2010. doi: 10.25080/Majora-92bf1922-00a

J. D. Hunter, "Matplotlib: A 2D graphics environment,"
Computing in Science and Engineering, vol. 9, no. 3, pp. 90-95, 2007. doi: 10.1109/MCSE.2007.55