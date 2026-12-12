# -*- coding: utf-8 -*-
"""Gene symbols in italic, protein/complex/pathway names in roman -- for figures.

Journal rule (J Genet, CONVENTIONS section):
    "Genotype names and symbols are always italicized, but phenotype, including
     name or symbol of the protein product of a gene ... is roman."

Figures carry that rule too, so the same whitelist used for the LaTeX text is
applied here -- but by *content*, not by position.  A tick label is italicised
only if its whole text is a known gene symbol, which means:

    NFKB1            -> italic
    HDAC1, BRCA1     -> italic
    HDAC inhibitor   -> roman   (whole string is not a symbol)
    JNK inh. VIII    -> roman   (a drug)
    Vorinostat       -> roman   (a drug)
    NF-kappaB, AP-1  -> roman   (complex / family)
    JAK/STAT         -> roman   (pathway)

That single rule is why the drug-target column of the manuscript's own table and
the gene column behave differently without special cases.
"""
import re

# symbols that are genes in this manuscript; TNF is a gene here because the
# figure panel is a list of effector genes, not a list of proteins.
GENES = frozenset("""
RELA NFKB1 NFKB2 STAT1 STAT3 JUN FOSL1 ETS1 E2F1
CXCL8 CXCL10 CCL5 IL6 IL1B IL24
MMP1 MMP3 MMP7 MMP9 MMP10 MMP13
PTGS2 SP1 SP3 CCND1 CDKN1A VEGFA MYC TP53 BCL2 BCL2L1
SPP1 SAA1 CSF2 CD274 CDH1 ERBB2 CA9 COL11A1
BRCA1 HDAC1 ESR1 EP300 KRAS CD14 S100A8 S100A9
ARHGAP19 RXRA AR TNF
""".split())

# longest first so that e.g. NFKB1 is not eaten by a shorter neighbour
_GENE_RE = re.compile(
    r"\b(" + "|".join(sorted(GENES, key=len, reverse=True)) + r")\b")


def split_runs(text):
    """Split *text* into [(chunk, is_gene), ...] preserving order and spacing."""
    out, pos = [], 0
    for m in _GENE_RE.finditer(text):
        if m.start() > pos:
            out.append((text[pos:m.start()], False))
        out.append((m.group(1), True))
        pos = m.end()
    if pos < len(text):
        out.append((text[pos:], False))
    return out


def gene_count(text):
    return len(_GENE_RE.findall(text))


def pptx_runs(text, size, bold, colour, italic_font=None):
    """Runs for python-pptx: (text, pt, bold, colour[, italic]) tuples."""
    runs = []
    for chunk, is_gene in split_runs(text):
        if is_gene:
            runs.append((chunk, size, bold, colour, True))
        else:
            runs.append((chunk, size, bold, colour, False))
    return runs


def italic_ticks(ax, which="y"):
    """Italicise only those tick labels whose text is exactly a gene symbol."""
    labels = ax.get_yticklabels() if which == "y" else ax.get_xticklabels()
    n = 0
    for lab in labels:
        if lab.get_text().strip() in GENES:
            lab.set_fontstyle("italic")
            n += 1
    return n
