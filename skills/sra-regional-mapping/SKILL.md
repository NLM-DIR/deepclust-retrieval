---
name: sra-regional-mapping
description: Map SRA long reads or paired reads to a requested genomic interval, evaluate clipping and competing placements, and interpret per-base locus depth.
---

# Regional read mapping

Start with the biological question. Depth in a BAM made against an isolated window measures alignments recruited to that window. Establish which genomic copy the reads support before describing the peak as coverage of a locus. Agreement between depth counters on one BAM verifies counting alone.

- Use the requested interval and flanks for candidate selection. Preserve the full, original read sequence, orientation and mate identifiers. Explain boundary clipping when a read extends outside the reference. Never trim off the sequence that could distinguish placements.
- Count primary alignments overlapping the region by aligned bases (CIGAR M, = or X). Exclude secondary and supplementary records from depth, and identify split primaries separately. Track insertions, deletions and clipping distinctly. For paired libraries, state whether overlapping mates contribute once to depth.
- Measure the distribution of total clipped bases (S and H at both ends) and clipped fraction by run, technology and region. When asked for unclipped reads use zero clipping. To recommend an allowance, compare retention across cutoffs with independent placement on the full reference. Give the denominator, the reads recovered, ambiguous cases and evidence lost. Keep thresholds specific to the data.
- For questionable peaks, compare full-read placements against the appropriate complete reference, retaining both mates where applicable. Include apparently end-to-end reads from repetitive sequence. Check primary coordinates, aligned fraction, mapping quality, alternatives and aligned bases inside the target. Distinguish candidate reads, reads that return to the target and reads that remain ambiguous. A chromosome-only comparison cannot rule out other chromosomes. A filtered zero is not evidence that the locus is absent.
- When depth is implausible, check the run yield against genome size and examine actual reads and CIGARs. Test long-read placement with full long reads. Short repeated words or profile correlations alone cannot establish where a long read originated.
- For raw depth, report integer per-base counts and separate run totals, mapped-read counts and regional depth. Label the reference scope, coordinates, filters, units and any binning or axis transform. State the biological limitation alongside the graph. Distinguish exact sequence duplicates, coordinate duplicates and duplicate flags when deduplication is requested.
