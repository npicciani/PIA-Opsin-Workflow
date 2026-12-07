# input

Drop your translated transcriptomes here, one file per transcriptome (FASTA of
translated ORFs, e.g. from TransDecoder). The file extension does not matter:
`.pep`, `.fasta`, `.faa`, or no extension at all are all picked up.

Snakemake reads this folder to decide what to run. Each file becomes one
transcriptome, named after the file with its sequence-file extensions removed:

| file dropped here                | transcriptome name          | output                                             |
| -------------------------------- | --------------------------- | -------------------------------------------------- |
| `Mnemiopsis_leidyi.pep`          | `Mnemiopsis_leidyi`         | `results/opsins/Mnemiopsis_leidyi.opsins.fasta`     |
| `Bolinopsis_infundibulum.faa`    | `Bolinopsis_infundibulum`   | `results/opsins/Bolinopsis_infundibulum.opsins.fasta` |
| `Beroe_ovata.pep.fasta`          | `Beroe_ovata`               | `results/opsins/Beroe_ovata.opsins.fasta`           |
| `Hormiphora_californensis`       | `Hormiphora_californensis`  | `results/opsins/Hormiphora_californensis.opsins.fasta` |

Extensions stripped from the name: `.aa`, `.fa`, `.faa`, `.fas`, `.fasta`,
`.fsa`, `.pep`, `.prot`, `.seq` (repeatedly, so `.pep.fasta` goes too). Any
other extension is kept as part of the name.

Ignored: this README, dot-files (`.gitignore`, `.DS_Store`, ...) and
subdirectories. Two files that reduce to the same transcriptome name
(`Beroe_ovata.pep` and `Beroe_ovata.fasta`), or a file name containing
whitespace, stop the run with an error asking you to rename one.

Everything you drop here is git-ignored -- it stays local to your copy of the
repo. The fixed reference files used by every run (baits, reference alignment,
reference tree) live one level up, in `resources/`.
