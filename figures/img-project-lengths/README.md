# Complete IMG project scaffold lengths

[Open the paired RNA/DNA comparison](paired_RNA_DNA_scaffold_lengths.png).

The figure covers complete projects from two sample labels in the same AR20 study, using IMG's official scaffold-count and length-distribution pages. It is not a selection of HMM hits. Native bin boundaries differ by project; no within-bin lengths are invented. See the [IMG PDF](../../reports/sections/08-img-m.pdf) for the table, source links and interpretation, and the [canonical evidence](../../data/project-evidence.json) for numerical data and fingerprints.

Reproduce metadata extraction with `scripts/deepclust/providers/img/img_project_statistics.py --config CONFIG`, then render with `scripts/deepclust/plots/plot_img_project_lengths.py --config CONFIG`. Pass project IDs, paths and plot settings in external configuration.
