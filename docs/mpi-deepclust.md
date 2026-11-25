# Cluster a FASTA with MPI DIAMOND-DeepClust

The MPI Bioinformatics Toolkit runs DIAMOND-DeepClust on the protein sequences you supply. It produces representative sequences and a representative-to-member cluster table. This service clusters your input; it does not search the published DeepClust database. It is separate from the repository’s local representative and full-database search workflows.

The batch script [`mpi_deepclust.py`](../scripts/deepclust/search/mpi_deepclust.py) submits **every FASTA record** without selecting or filtering sequences. The script requires Python 3 and Biopython from the repository’s `requirements.txt`, and HTTPS access to the MPI Toolkit. Use a writable output directory and a new output prefix.

## Run

From the repository root, replace both paths with your own absolute paths:

```bash
python scripts/deepclust/search/mpi_deepclust.py \
  --fasta /absolute/path/to/proteins.faa \
  --identity 80 \
  --coverage 80 \
  --base-url https://toolkit.tuebingen.mpg.de \
  --output-prefix /absolute/path/to/results/mpi_clusters \
  --http-timeout 120 \
  --poll-seconds 10 \
  --max-wait-seconds 3600
```

`--identity` and `--coverage` are percentages. The example uses the MPI page’s 80% defaults; choose values appropriate for the experiment. The script checks that both values are offered by the service. These are clustering thresholds, not BLAST E-values. The service describes its clustering as heuristic, so threshold satisfaction is not guaranteed for every assignment.

The service’s [tool configuration](https://toolkit.tuebingen.mpg.de/api/tools/diamond_deepclust/) gives the current available threshold choices. The toolkit’s [tool inventory](https://toolkit.tuebingen.mpg.de/api/tools/) currently lists up to 50,000 protein records and 30,000 characters per sequence for this tool; check the live inventory for changes. The MPI service receives the complete input FASTA and runs remotely.

## Output and recovery

The output prefix produces:

- `.input.faa`: the submitted protein records.
- `.job.json`: the service job ID, thresholds, input checksum and submission response.
- `.clusters.tsv`: the service’s cluster table, with representative and member IDs.
- `.representatives.faa`: the representative sequences returned by the service.
- `.result.json`: validated record counts and checksums of the returned files.

The script checks that the cluster table accounts for every input record. It does not modify or silently substitute the service’s results. Existing outputs prevent an accidental new submission unless `--overwrite` is supplied. To rerun at the same prefix and replace its previous output files, add `--overwrite` to the command. The script prints each file it replaces and refuses to replace the input FASTA.

If polling stops before the result is available, rerun the same command with `--resume-job JOB_ID`, using the job ID in `.job.json`. The script checks the input checksum and parameters against the receipt and does not resubmit the job. It will refuse to overwrite an already validated result. If a network error occurs during submission before a job ID is received, check the service before submitting again: the server may have accepted the request.

For the MPI Toolkit web interface, open [DIAMOND-DeepClust](https://toolkit.tuebingen.mpg.de/tools/diamond_deepclust), provide the protein FASTA, set identity and member coverage, and submit the job. The page reports representative sequences and cluster assignments.
