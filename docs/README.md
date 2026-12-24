# Window enumeration in gene neighbourhoods

![Two ways to select flanks in a 21-ORF window. A pair checks two positions. An interval checks every flank within its bounds. The centre sets the orientation.](window-templates.svg)

The centre fixes position 0 and the direction of transcription. Each selected flank must match both the protein family and the relative strand orientation. Choosing two of the 20 flanks gives **190 pairs**. Extending from the centre by zero to ten positions on each side and requiring at least three flanks gives **115 contiguous intervals**.

- [Interactive template viewer](window-templates.html) — use **Download raw file**, then open the saved HTML in a browser. Select a matrix cell or play through all 305 templates offline.
- [Matched tests of flanking gene arrangements](matched-enrichment.pdf) — a two-page methods note covering control selection, enumeration, the exact conditional test and odds ratio estimation.
