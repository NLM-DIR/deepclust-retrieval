# Installation

Use a Linux system with Conda, Python 3.11 and a writable project directory. The commands below start inside `defense-islands/`. The instructions install the software and download the matching reference data from NCBI public FTP over HTTPS. The download step requires curl, GNU tar and sha256sum.

## 1. Install the software

```bash
conda create -n defense-islands --override-channels -c conda-forge -c bioconda \
  python=3.11 pip blast=2.17.0 hmmer=3.4
conda activate defense-islands
python -m pip install -r requirements.txt
python -m pip check
python -c 'import Bio, pyrodigal, pyhmmer, macsypy, defense_finder'
makeblastdb -version
blastdbcmd -version
psiblast -version
hmmsearch -h | head -n 3
defense-finder version
```

| Component | Role |
|---|---|
| Python 3.11 and Biopython 1.81 | FASTA, GenBank, sequence handling and workflow |
| [Pyrodigal 3.3.0](https://pyrodigal.readthedocs.io/en/v3.3.0/api/gene_finder.html) | Metagenomic gene prediction restricted to translation table 11 |
| [NCBI BLAST+ 2.17.0](https://www.ncbi.nlm.nih.gov/sites/books/NBK569861/) | `makeblastdb`, `blastdbcmd` and `psiblast` |
| [DefenseFinder 3.0.0](https://pypi.org/project/mdmparis-defense-finder/3.0.0/) | Detection of defense systems using MacSyFinder 2.1.4, PyHMMER 0.12.0 and [HMMER 3.4](https://anaconda.org/bioconda/hmmer) |
| [Bioconda BLAST package](https://anaconda.org/bioconda/blast) | BLAST+ distribution used by the example installation |

The Python package names and direct version pins are in [requirements.txt](requirements.txt). Pip resolves the remaining dependencies. Existing installations can be used by setting absolute executable paths and the DefenseFinder search path in the local configuration.

## 2. Download the model bundle

[Download the model bundle](https://ftp.ncbi.nlm.nih.gov/pub/tolstoy/defense-islands/islands-models-20261219.tar.gz) · [SHA-256 checksum](https://ftp.ncbi.nlm.nih.gov/pub/tolstoy/defense-islands/islands-models-20261219.tar.gz.sha256)

The 2026-12-19 archive is 248 MB compressed. It extracts 2,610 files into `data/islands/` and uses about 540 MB there. Keep space for both copies and your analysis output. Use a fresh destination. If you already have this verified bundle, set `ISLANDS_DATA` to the absolute path of the folder containing `models.json` and continue to step 3.

```bash
base=https://ftp.ncbi.nlm.nih.gov/pub/tolstoy/defense-islands
file=islands-models-20261219.tar.gz
mkdir -p data && (
  cd data &&
  curl -fSLO "$base/$file" &&
  curl -fSLO "$base/$file.sha256" &&
  sha256sum -c "$file.sha256" &&
  tar -xzf "$file" --keep-old-files -C .. &&
  cd islands &&
  sha256sum --check --quiet SHA256SUMS
) && export ISLANDS_DATA="$PWD/data/islands"
```

Stop on any error. The first check verifies the downloaded archive before extraction. The second checks every listed file. The archive SHA-256 is

```text
d889c2f93ec65dfe39a0f2ce2a9ff9ad80212d3740c492ccb32e0726c5597bc1
```

The extracted layout matches [models.example.json](models.example.json). Preserve the original license and citation information in each model package.

```text
data/islands/
    models.json
    SHA256SUMS
    arcog.lst
    arcog.zip
    arCOGs_defense.lst
    arCOGs_house_keeping.lst
    defimo/
        CasFinder/
        defense-finder-models/
```

The reference layout uses one ZIP of 13,105 aligned protein FASTAs. Each entry is a root-level file named like `arCOG11399.FASTA` with the consensus first. Each `arcog.lst` entry names one alignment without its extension. The two classification files contain one `arCOG` ID with five digits per line. Blank lines and lines beginning with `#` are allowed in the classification files. Both DefenseFinder model packages use release 3.1.0 with their metadata, definitions and HMM profiles unpacked. Keep their internal directory structure. The reference bundle occupies about 540 MB.

All model paths in `models.json` must resolve inside the bundle. The program reads ZIP entries directly, passes the unpacked model root to DefenseFinder and skips its remote model version check. The manifest's release field records provenance. Use the checksums to verify the actual files.

## 3. Write your local settings

The following command resolves tools in the active environment, sets the path to your bundle and preserves the search parameters in [islands.example.json](islands.example.json). It creates a new private configuration and fails if the file exists.

```bash
python - <<'PY'
import json, os, shutil
from pathlib import Path
cfg = json.loads(Path("islands.example.json").read_text())
cfg["model_config"] = str((Path(os.environ["ISLANDS_DATA"]) / "models.json").resolve(strict=True))
for key, command in [("makeblastdb", "makeblastdb"), ("blastdbcmd", "blastdbcmd"),
                     ("psiblast", "psiblast"), ("defensefinder", "defense-finder")]:
    path = shutil.which(command)
    if not path:
        raise SystemExit(f"Missing {command}")
    cfg[key] = os.path.abspath(path)
for program in ("hmmsearch", "macsyfinder"):
    if not shutil.which(program):
        raise SystemExit(f"Missing {program}")
cfg["defensefinder_path"] = os.environ["PATH"]
with open("islands.local.json", "x") as handle:
    json.dump(cfg, handle, indent=2)
PY
mkdir -p runs
python islands.py --help
```

The example uses four one-thread PSI-BLAST jobs and four DefenseFinder workers. The stages run in sequence. Adjust `workers` and `defensefinder_workers` to your allocation. Keep input data, the local configuration, outputs and logs out of Git. Return to the [run examples](README.md#run).


## 4. Prepare the search database

The model archive supplies the queries and family lists. Supply the complete reference protein collection separately. Set `DB` to a BLAST protein index prefix without the file extension. To build it from a reference FASTA in a new directory, run the following once.

```bash
mkdir reference
DB="$PWD/reference/ArchProt"
makeblastdb -in ArchProt.fsa -dbtype prot -parse_seqids -out "$DB"
blastdbcmd -db "$DB" -dbtype prot -info
```

Record the source FASTA checksum, sequence order, BLAST version, entry count and total residues. The historical collection had 15,424,150 proteins and 4,337,221,891 residues. Counts alone cannot establish identity. Keep the original collection and its order for a reproduction. Changing the population can change which proteins rank within the reporting limit.

Pass `--database "$DB"` on every run. When new proteins are absent, explicitly add `--add-input-proteins` to index them in the new output directory and search both volumes. This changes the search population. A conflicting sequence under an existing ID stops the run.
