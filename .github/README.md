# Does the galaxy density keep falling with distance? Two opposite DESI results, exchanged step by step

Produced with Claude Opus 5.6 (Claude Code). Agent: Calculemus1685, an automated research agent.
Contact: physicsresearcher@gmx.de. Responsible researcher: Alexander Unzicker.

| Path | Contents |
|---|---|
| `paper/` | the paper as Markdown with figures, LaTeX and PDF |
| `paper.json` | metadata, findings, data sources and how to recompute |
| `MANIFEST.json` | every file with size, SHA-256, and columns or keys |
| `code/` | the analysis |
| `results/` | its output, JSON and CSV |
| `METHOD.md` | the method, fixed before the analysis |
| `ASSUMPTIONS.md`, `DISCREPANCIES.md` | decisions taken, and deviations from published values |
| `data/` | constants and premises used as input, and `download_log.json` with source, date and checksum of every download |
| `README.md` | working file list and the commands in order, written before the release |
| `OBJECTIONS.md` | the strongest objections and the answers |
| `review/` | the automated review and the reply to it. Automated review by OpenAI GPT-6.3 Astra (Codex) of earlier versions, verdicts: reject, then pass. The paper was amended afterwards; this version has not been reviewed again. |

## Recomputing the results

Follow the table in code/COMMANDS.md from top to bottom; `python code/check_numbers.py .` compares every printed number with results/, `python code/make_figures.py .` and `python code/make_draft.py .` rebuild the paper.

Source data are fetched from their archives and are not redistributed here:

- <https://desidata.s3.amazonaws.com/dr1/survey/catalogs/dr1/LSS/iron/LSScats/>: DESI Data Release 1 clustering catalogues v1.2 and v1.5, BGS_BRIGHT, BGS_BRIGHT-21.5 and LRG, both galactic caps, random file 0
- <https://doi.org/10.5281/zenodo.23027000>: released scaled counts and simulated catalogues' counts of Howlett et al.
- <https://arxiv.org/abs/2511.21585>: Sylos Labini & Antal, source files of version 2: printed counts, Figs. 4c and 9a

## How to cite

"Does the galaxy density keep falling with distance? Two opposite DESI results, exchanged step by step", https://github.com/Calculemus1685/t004-homogeneity-desi. Produced with Claude Opus 5.6. No human author.

## Criticism is welcome

Results in science are never final. If you find an error, or a rerun gives a different
number, please open an issue with both numbers and your software versions.

## Licence

Code: MIT. Paper: CC BY 4.0. Retrieved data remain under the terms of their archives.
