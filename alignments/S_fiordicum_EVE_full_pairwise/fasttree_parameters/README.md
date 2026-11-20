# FastTree parameter comparison

**None of the four approved parameter changes reunited Filoviridae into a single
exclusive group.** The separated filovirus group and the three-protein query
group were retained in every tree. The published tree/PNG remains unchanged.

All runs used the same 3,052 rows, 186 query-position columns, original sequence
order and random seed 42 with FastTree 2.1.4. There are 612 distinct projected
alignment strings. Lowercase A3M insertions were removed exactly as in the
baseline; no sequences, columns, motifs or gaps were otherwise changed.

| Run | Separated filovirus group support | Query group support | Filoviridae reunited? | Wall time, s |
|---|---:|---:|---|---:|
| Existing JTT baseline | 0.999 | 0.94 | No | — |
| JTT + pseudocounts | 1.0 | 0.939 | No | 13.699 |
| WAG | 0.999 | 0.952 | No | 14.497 |
| WAG + pseudocounts | 0.998 | 0.909 | No | 14.444 |
| More thorough JTT search | 0.999 | 0.936 | No | 49.424 |

Support values are FastTree local SH-like supports, not conventional bootstrap
percentages. The filovirus group has ten accessions representing seven distinct
full protein sequences. The query group is S_fiordicum_EVE,
I_unifasciatus_EVE and metaclust_all_UPI000600BB1B.

## What was tested

- `pseudo`: baseline plus `-pseudo`, which adjusts initial distance estimation
  when sequences have little or no overlap. It does not reconstruct missing
  alignment residues.
- `wag`: `-wag`, replacing JTT with WAG.
- `wag_pseudo`: `-wag -pseudo`.
- `thorough`: `-mlacc 3 -slownni -spr 4 -mlnni 20`, increasing branch optimization
  accuracy and topology-search effort. Other model settings remain unchanged.

All runs retained CAT20 and 1,000 local support resamples. The exact commands,
input fingerprints and per-run output hashes are in `comparison.json`.

## Interpretation and validation

The separation persists across these tested settings. This rules out these
particular parameter choices as a simple fix; it does not establish that the
deep relationships are correct or identify the cause of the separation.
The query's visual proximity to the filovirus group is not a sister relationship.
The short local alignments and unequal coverage remain unchanged limitations.
No alternative was selected simply for matching taxonomy. CAT log-likelihoods
were not used to rank runs, because FastTree warns that they may not be
comparable across runs. Gamma evaluation was not among the approved tests.

Comparison uses **unrooted edge bipartitions**, so a drawing root cannot create
an apparent improvement. For each selected group, the receipt records the
smallest edge side containing all its members. A support attached to a larger
mixed group is not support for monophyly of the selected members. For all 847
explicitly labeled Filoviridae, every run's enclosing edge side includes other
known families. Unassigned proteins are not treated as known non-filoviruses.

All four outputs contain exactly the original 3,052 tip IDs. The original A3M,
baseline Newick, baseline log and plotting metadata fingerprints remained
unchanged. Original input order was reconstructed from the recorded build
procedure: first query followed by the sorted remaining IDs. No branch was
manually moved and no taxonomy constraint was used.

## Files

| File | Contents |
|---|---|
| `pseudo.nwk`, `pseudo.log` | Pseudocount test tree and complete FastTree stderr. |
| `wag.nwk`, `wag.log` | WAG test tree and complete stderr. |
| `wag_pseudo.nwk`, `wag_pseudo.log` | Combined WAG/pseudocount tree and stderr. |
| `thorough.nwk`, `thorough.log` | More thorough search tree and stderr. |
| `comparison.json` | Commands, fingerprints, runtimes, membership checks and branch comparisons. |
| `README.md` | This completed-results report. |

The existing baseline is [../combined_days_motif.tree.nwk](../combined_days_motif.tree.nwk).
The one-time procedure and explicit configuration are
[../provenance/fasttree_parameter_check.py](../provenance/fasttree_parameter_check.py)
and [../provenance/fasttree_parameter_check.config.json](../provenance/fasttree_parameter_check.config.json).
Run the procedure with `python fasttree_parameter_check.py --config CONFIG`.
The configuration keeps all paths, accessions and the four approved option sets
outside the script. It creates four Newick/log pairs and one comparison receipt.
