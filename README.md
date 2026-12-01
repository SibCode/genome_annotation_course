# genome_annotation_course
Genome annotation course Bioinformatics Master University of Bern / Fribourg

Folder structure is as follows:

- scripts (contains all scripts)
  - 01_aaa.sh
  - 02_bbb.sh
  - ... etc. (for each step)
- scripts/logs (contains all SLURM error and output logs)
- outputs (contains all output files of scripts)
  - 01_aaa
  - 02_bbb
  - ... etc. (for each script that has outputs)
- data (contains raw data provided for assembly / necessary)
- plots (containts plots and figures)
- results (contains comparisons etc.)

Due to data amount and sensitivity of the data, logs, plots and results are gitignored.

Scripts were run in order unless specified.