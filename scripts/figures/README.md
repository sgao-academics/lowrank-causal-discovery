# Figure scripts

The scripts that produced the six figures of the manuscript, exactly as run. They
are kept here so that the data-availability statement covers the figures and not
only the numeric analyses.

| Script | Output | Manuscript figure |
| :--- | :--- | :--- |
| `fig1_mechanism.py` | `fig1_mechanism.pdf` | Figure 1 |
| `fig2_combined.py` | `fig2_combined.pdf` | Figure 2, panels a-f |
| `fig3_transfer.py` | `fig3_transfer.pdf` | Figure 3, panels a-d |
| `figS1_S3.py` | three supplementary PDFs | Supplementary Figures S1-S3 |
| `make_cmyk_tiff.py` | the six submission TIFFs | 175 mm at 600 dpi, CMYK |

`figstyle.py` and `palette.py` are the house style modules the scripts import;
they are copied here unchanged so the scripts do not depend on a path outside the
package.

Notes on running them:

* Paths inside the scripts are absolute, as they were on the workstation that
  produced the figures (`D:/NO.1/cancer_application/data/indian_oral` for the
  cohort statistics, `analysis/checkpoints` for the network). Point those two
  constants at your own copies.
* `figS1_S3.py` reads the benchmark checkpoints in `analysis/checkpoints`.
* The three main figures are drawn at 159.2 mm and placed at `\textwidth`; the
  TIFFs are rendered from the PDFs at 175 mm, the full print width.
* In the CMYK export, type, ticks and axes are converted to K alone (the house
  ink colour is #3f3a5b, which as a four-colour build would be a 79/92/0/64
  split); coloured panels keep the UCR split.
