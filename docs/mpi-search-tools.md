# Run MPI HHpred, HHblits, HMMER and PSI-BLAST

The MPI Bioinformatics Toolkit offers four sequence-analysis services. The repository provides a script for each:

- [`mpi_hhpred.py`](../scripts/deepclust/search/mpi_hhpred.py)
- [`mpi_hhblits.py`](../scripts/deepclust/search/mpi_hhblits.py)
- [`mpi_hmmer.py`](../scripts/deepclust/search/mpi_hmmer.py)
- [`mpi_psiblast.py`](../scripts/deepclust/search/mpi_psiblast.py)

The scripts submit a sequence or alignment to the selected remote service and retrieve its advertised result files. They require Python 3 and HTTPS access to the MPI Toolkit. The input is sent to MPI; it is not processed locally. MPI’s current HMMER interface accepts protein sequences or alignments, not an uploaded HMM model.

## Run

From the repository root, use an absolute input path and a new output directory. For example:

```bash
python scripts/deepclust/search/mpi_hhblits.py \
  --input /absolute/path/to/query.faa \
  --output-dir /absolute/path/to/results/hhblits \
  --base-url https://toolkit.tuebingen.mpg.de \
  --http-timeout 120 \
  --poll-seconds 10 \
  --max-wait-seconds 3600
```

Use the same arguments with the HHpred, HMMER or PSI-BLAST script. The scripts read the service’s current suggested parameter defaults at submission and print and save the values used. Override a setting by adding `--parameter NAME=VALUE`; repeat this option for several settings. For example:

```bash
--parameter hhblitsdb=UniRef30 --parameter maxrounds=3
```

Check current options and defaults using the service’s configuration endpoints: [HHpred](https://toolkit.tuebingen.mpg.de/api/tools/hhpred/), [HHblits](https://toolkit.tuebingen.mpg.de/api/tools/hhblits/), [HMMER](https://toolkit.tuebingen.mpg.de/api/tools/hmmer/) and [PSI-BLAST](https://toolkit.tuebingen.mpg.de/api/tools/psiblast/). The scripts validate overridden values against the advertised options. An inclusion E-value can have a different role from an output threshold; consult the corresponding MPI tool page when selecting parameters.

Each output directory contains `job.json` with the job ID, input checksum and submitted settings, the result files advertised by MPI, `service_results.json` with MPI’s structured result data, and `result.json` with their checksums. The script prints the advertised filenames and stops if the service advertises more than 50 files. It will not overwrite an existing output directory.

If polling times out after submission, use the same arguments plus `--resume-job JOB_ID`. The ID is in `job.json`. The input and parameters must match the receipt. A failed submission request is not retried automatically because the server may already have accepted it.

MPI may change parameter defaults, databases or result formats. These scripts retrieve advertised result files; they do not claim that the returned files contain every possible hit or that the service databases match the local DeepClust databases.

## Validation

Live MPI tests using a public ubiquitin sequence completed for HHblits, HMMER and PSI-BLAST. Their structured results were retrieved, as were the files advertised by the service. Two HHpred submissions were accepted but ended in MPI error status, including one that let the server choose its own defaults. The API did not provide an error message, so successful HHpred result retrieval remains unverified. The scripts report MPI error status rather than treating it as a completed result.
