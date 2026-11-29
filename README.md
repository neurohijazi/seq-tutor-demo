# seq-tutor demo

A browser demo of seq-tutor: single-cell RNA-seq analysis as open, editable R code that
you can change with sliders or by typing, and see what each change does.

**Open it:** https://neurohijazi.github.io/seq-tutor-demo/

R and Seurat run inside your browser tab (through [webR](https://docs.r-wasm.org/webr/latest/)).
There is no server, and nothing you do is sent anywhere. The first visit downloads R and its
packages (about 220 MB) and takes a few minutes.

To use your own data, press "Load data" and pick a file or folder. The page says what kind of
data it is and why, and asks only for what it cannot work out. Your files are read by the
browser tab and kept in your browser; they are not uploaded.

This repository holds only the built website. In this browser version, marker-gene p-values
below about 1e-16 are shown as 0; the page says so on that step.

## Data

The demo dataset has been removed from this repository while its licence is confirmed, so
the demo does not currently run.
