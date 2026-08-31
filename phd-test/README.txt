gbm_filter -- selecting TCGA-GBM patients by clinical feature completeness
==========================================================================

Plain-ASCII quick start. README.tex (typeset with "make readme") is the full
document; everything below is also covered there.


WHAT IT DOES
------------
Reads a list of clinical feature names and writes out every patient that

  (a) appears in GBM_RNAseqdata_HTSEQ_FKPM.harmonized.txt, and
  (b) has a value for EVERY feature named in the input file, looked up across
      clinical_patient_GBM.txt, clinical_followup_GBM.txt and
      clinical_drug_GBM.txt,

together with the value of each requested feature. Output is plain ASCII.


REQUIREMENTS
------------
A C++17 compiler and make. No third-party libraries.
Developed and tested with g++ 13.3.0 (Ubuntu 13.3.0-6ubuntu2, x86-64 Linux)
and GNU Make 4.3. Any g++ >= 7 or clang++ >= 5 will do.


COMPILING
---------
    make

or, without make:

    g++ -std=c++17 -O2 -Wall -Wextra -pedantic -o gbm_filter src/main.cpp


RUNNING
-------
    ./gbm_filter --input examples/features.txt \
                 --output result.txt \
                 --data-dir /path/to/data

The results are then in result.txt. Without --output they go to standard
output. A summary goes to standard error (silence it with --quiet).

Only the FIRST LINE of the expression matrix is ever read -- it is the only
line carrying sample barcodes; the rest are gene rows of expression values.
If that ~100 MB file is awkward to move, extract its header

    head -n 1 GBM_RNAseqdata_HTSEQ_FKPM.harmonized.txt > rnaseq_header.txt

and use it directly; the answer is identical:

    ./gbm_filter -i examples/features.txt -d data/ --rnaseq rnaseq_header.txt


OPTIONS
-------
  -i, --input FILE       feature list, one name per line (required)
  -o, --output FILE      write results here (default: standard output)
  -d, --data-dir DIR     directory holding the four data files (default ".")
  -f, --format FORMAT    matrix (default) | aligned | long | list
      --multi-sep STR    separator between multiple values in a cell ("; ")
      --rnaseq FILE      override the expression matrix path
      --patient FILE     override clinical_patient_GBM.txt
      --followup FILE    override clinical_followup_GBM.txt
      --drug FILE        override clinical_drug_GBM.txt
      --bracketed-as-value  treat [Not Available] etc. as real values
  -q, --quiet            suppress the summary on standard error
  -h, --help             usage
  -V, --version          version

Exit status: 0 success, 1 data or I/O error, 2 command-line error.


INPUT FILE
----------
One feature name per line; quotes optional, blank lines and #-comments
skipped, duplicates dropped, order preserved, no limit on the count.
See examples/features.txt for the nine-item list from the task sheet.


OUTPUT FORMATS
--------------
  matrix   (default) tab-separated, one column per patient, one row per
           feature, preceded by patient_barcode and patient_id rows
  aligned  the same table padded into aligned columns for reading
  long     one patient/feature/value record per line; stays narrow
  list     just the identifiers of the selected patients


HOW THE DATA ARE INTERPRETED
----------------------------
Join key: the first three hyphen-separated fields of a barcode, so the sample
TCGA-28-2513-01A-01R-1850-01 belongs to patient TCGA-28-2513. A patient with
several samples counts once.

File dialects: both are detected automatically, per file --
  * GDC "biotab": tab separated, unquoted, with extra descriptive header lines.
  * R write.csv: comma separated, quoted, with an unnamed leading row-name
    column that shifts every data column by one.
The delimiter is read off the header line; the column shift is measured by
testing which alignment makes bcr_patient_barcode actually hold TCGA barcodes.
Quoted fields are parsed per RFC 4180, so a value may contain the delimiter.
bcr_patient_barcode is located by name, not position -- in the follow-up table
it is the last column, not the first.

Missing values: a cell is not a value when it is empty, a bare null token
(NA, N/A, null, NaN, -, --, .), or a bracketed TCGA placeholder
([Not Available], [Unknown], [Not Applicable], [Not Evaluated], [Pending],
[Discrepancy]). Pass --bracketed-as-value to count the bracketed forms.

One patient, many rows: all rows are read and the distinct non-missing values
are joined with "; ". A patient given Temodar and Avastin shows both.

Features in several files: every occurrence is read and the values pooled, so
a value found in any file satisfies the feature.


SELF-TEST
---------
    make test

Generates synthetic data in both dialects and checks the results against the
outcome worked out by hand. Twenty-one checks; all should report "ok".


FILES
-----
  src/main.cpp            the complete program
  Makefile                build, test and typeset targets
  README.tex              full documentation (LaTeX)
  README.txt              this file
  examples/features.txt   the nine-feature input file from the task sheet
  examples/example-output.txt       the result for the supplied data
  examples/example-output-long.txt  the same result in long form
  tests/make_fixtures.sh  generates the synthetic test data
  tests/run_tests.sh      the self-test
