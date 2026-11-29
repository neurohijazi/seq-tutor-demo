# seq-tutor demo

A browser demo of seq-tutor: single-cell RNA-seq analysis as open, editable R code that
you can change with sliders or by typing, and see what each change does.

**Open it:** https://neurohijazi.github.io/seq-tutor-demo/

R and Seurat run inside your browser tab (through [webR](https://docs.r-wasm.org/webr/latest/)).
There is no server, and nothing you do is sent anywhere. The page opens on results computed
ahead of time. R and its packages (about 220 MB) are downloaded when you first change
something, which takes a minute or two.

To use your own data, press "Load data" and pick a file or folder. The page says what kind of
data it is and why, and asks only for what it cannot work out. Your files are read by the
browser tab and kept in your browser; they are not uploaded.

This repository holds only the built website. In this browser version, marker-gene p-values
below about 1e-16 are shown as 0; the page says so on that step.

## Data

Demo data: [3k PBMCs from a Healthy Donor](https://www.10xgenomics.com/datasets/3-k-pbm-cs-from-a-healthy-donor-1-standard-1-1-0),
10x Genomics, licensed [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The files
under `data/` are unmodified.
