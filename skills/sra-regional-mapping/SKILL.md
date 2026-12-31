---
name: sra-regional-mapping
description: Map SRA long reads or paired reads to a requested genomic interval, evaluate clipping and competing placements, and interpret per-base locus depth.
---

# Regional read mapping

## Confirm where to run jobs

Before starting a new analysis, assembly, or retry, ask the user where to run it unless the user has already specified the location for that exact job. State the chosen host or farm queue and verify it before launching. A previously used host, farm exception, or available resource is never a default for another job.

If the requested host is unavailable, access is denied, or resources are insufficient, report the blocker. Ask again before switching hosts or submitting to a farm, even if a different location was approved earlier. Never silently fall back. A request to try a specific host supersedes earlier location choices. Keep separate workflows on their own explicitly approved hosts.

## Deliver HTML reports

Whenever the user requests HTML, include the full, clickable GitHub URL on one line in the final answer. For an approved GitHub Pages report, give the direct browser URL and verify that it serves the requested HTML and latest changes. Keep the existing report URL when updating it. For private GitHub content, use the full authorized repository file URL and explain any viewing limitation. If publication is blocked or unauthorized, say so explicitly. Never publish private data or invent a live link.

## Stream SRA reads during recruitment

For SRA read recruitment, pass the run accession to a streaming reader and pipe reads directly into the mapper. Disable persistent SRA caching for the job. Keep the requested recruited reads and both mates of selected pairs. Do not stage a whole run as an SRA, SRA Lite or FASTQ file, including temporary copies. Do not prefetch a run or download it to verify a checksum. Only an explicit request for a particular file or integrity check authorizes that operation.

Before launching a saved workflow, check the code path for automatic downloads and checksum gates. If direct streaming fails, report the failure and ask before switching to a disk-based approach. Check the reader and mapper exit statuses and report how many reads or pairs were processed and retained.

## Evaluate regional alignments

Start with the biological question. Depth in a BAM made against an isolated window measures alignments recruited to that window. Establish which genomic copy the reads support before describing the peak as coverage of a locus. Agreement between depth counters on one BAM verifies counting alone.

- Use the requested interval and flanks for candidate selection. Preserve the full, original read sequence, orientation and mate identifiers. Explain boundary clipping when a read extends outside the reference. Never trim off the sequence that could distinguish placements.
- Count primary alignments overlapping the region by aligned bases (CIGAR M, = or X). Exclude secondary and supplementary records from depth, and identify split primaries separately. Track insertions, deletions and clipping distinctly. For paired libraries, state whether overlapping mates contribute once to depth.
- Measure the distribution of total clipped bases (S and H at both ends) and clipped fraction by run, technology and region. When asked for unclipped reads use zero clipping. To recommend an allowance, compare retention across cutoffs with independent placement on the full reference. Give the denominator, the reads recovered, ambiguous cases and evidence lost. Keep thresholds specific to the data.
- For questionable peaks, compare full-read placements against the appropriate complete reference, retaining both mates where applicable. Include apparently end-to-end reads from repetitive sequence. Check primary coordinates, aligned fraction, mapping quality, alternatives and aligned bases inside the target. Distinguish candidate reads, reads that return to the target and reads that remain ambiguous. A chromosome-only comparison cannot rule out other chromosomes. A filtered zero is not evidence that the locus is absent.
- When depth is implausible, check the run yield against genome size and examine actual reads and CIGARs. Test long-read placement with full long reads. Short repeated words or profile correlations alone cannot establish where a long read originated.
- For raw depth, report integer per-base counts and separate run totals, mapped-read counts and regional depth. Label the reference scope, coordinates, filters, units and any binning or axis transform. State the biological limitation alongside the graph. Distinguish exact sequence duplicates, coordinate duplicates and duplicate flags when deduplication is requested.
