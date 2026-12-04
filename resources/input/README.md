# input

Put your translated transcriptomes here, one file per transcriptome, named
`{transcriptome}.pep` (FASTA of translated ORFs, e.g. from TransDecoder).

Snakemake globs this folder to decide what to run: a file `Mnemiopsis_leidyi.pep`
dropped here produces `results/opsins/Mnemiopsis_leidyi.opsins.fasta`.

These `.pep` files are git-ignored -- they stay local to your copy of the repo.
The fixed reference files used by every run (baits, reference alignment,
reference tree) live one level up, in `resources/`.
