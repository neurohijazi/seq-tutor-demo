function e(e){return new Promise((t,n)=>{e.oncomplete=e.onsuccess=()=>t(e.result),e.onabort=e.onerror=()=>n(e.error)})}function t(t,n){let r,i=()=>{if(r)return r;let i=indexedDB.open(t);return i.onupgradeneeded=()=>i.result.createObjectStore(n),r=e(i),r.then(e=>{e.onclose=()=>r=void 0},()=>{r=void 0}),r};return(e,t)=>i().then(r=>t(r.transaction(n,e).objectStore(n)))}var n;function r(){return n||=t(`keyval-store`,`keyval`),n}function i(t,n=r()){return n(`readonly`,n=>e(n.get(t)))}function a(t,n,i=r()){return i(`readwrite`,r=>(r.put(n,t),e(r.transaction)))}var o=`# Single-cell RNA-seq with Seurat, on the public PBMC3k dataset (10x Genomics).
# Follows the official Seurat guided clustering tutorial; at the default values it
# must reproduce that tutorial's numbers (tests/test_recipe.py).
# Run from the repository root: Rscript recipes/scrna_seurat.R

# %% load: Load the count matrix
#' A 10x run gives three files: the counts (\`matrix.mtx\`), the gene names and the cell
#' barcodes. \`Read10X\` joins them into one genes-by-cells matrix of raw counts.
#' \`CreateSeuratObject\` wraps that matrix and drops genes seen in very few cells and
#' barcodes with very few genes, which are mostly empty droplets.
library(Seurat)
counts <- Read10X("data/pbmc3k/filtered_gene_bc_matrices/hg19")
min_cells <- 3       #| 0..50 step 1 | Keep genes detected in at least this many cells
min_features <- 200  #| 0..1000 step 50 | Keep cells with at least this many detected genes
pbmc <- CreateSeuratObject(counts, project = "pbmc3k",
                           min.cells = min_cells, min.features = min_features)
pbmc

# %% qc: Measure cell quality
#' Three numbers per cell: how many genes were detected (\`nFeature_RNA\`), how many
#' molecules were counted (\`nCount_RNA\`), and what percentage of them came from
#' mitochondrial genes (\`percent.mt\`, genes whose names match \`mito_pattern\`: \`MT-\` in
#' human, \`mt-\` in mouse).
#' Each violin shows the spread of one number over all cells. A broken or dying cell
#' loses cytoplasmic RNA, so it shows few genes and a high mitochondrial percentage.
mito_pattern <- "^MT-"
pbmc[["percent.mt"]] <- PercentageFeatureSet(pbmc, pattern = mito_pattern)
VlnPlot(pbmc, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

# %% filter: Remove low-quality cells
#' Cells with very few genes are likely empty droplets or debris; cells with very many
#' are likely two cells captured together; a high mitochondrial percentage suggests a
#' damaged cell. These cut-offs are the tutorial's choices for this dataset: read them
#' off the violins above rather than reusing them on other data.
min_genes <- 200   #| 0..1000 step 50 | Remove cells with this many detected genes or fewer
max_genes <- 2500  #| 500..6000 step 100 | Remove cells with this many detected genes or more
max_mt <- 5        #| 0..30 step 0.5 | Remove cells at or above this mitochondrial percentage
keep <- pbmc$nFeature_RNA > min_genes & pbmc$nFeature_RNA < max_genes &
  pbmc$percent.mt < max_mt
if (!any(keep)) stop("This filter removes every cell: loosen the thresholds.")
pbmc <- pbmc[, keep]
table(kept = keep)

# %% normalize: Normalize for sequencing depth
#' Cells are sequenced to different depths, so raw counts are not comparable between
#' cells. Each count is divided by its cell's total, multiplied by the scale factor,
#' and log-transformed (log1p), which also tames the very large values.
scale_factor <- 10000  #| 1000..1000000 step 1000 | Every cell is rescaled to this total before the log
pbmc <- NormalizeData(pbmc, normalization.method = "LogNormalize",
                      scale.factor = scale_factor, verbose = FALSE)

# %% variable_genes: Find the most variable genes
#' Most genes vary little between cells and add only noise. This keeps the genes whose
#' variance is highest relative to what their average expression predicts ("vst").
#' In the plot each dot is a gene: x is average expression, y is that standardized
#' variance; the selected genes are in red and the ten most variable are labelled.
n_variable <- 2000  #| 500..5000 step 100 | How many variable genes to keep for PCA
pbmc <- FindVariableFeatures(pbmc, selection.method = "vst", nfeatures = n_variable,
                             verbose = FALSE)
LabelPoints(VariableFeaturePlot(pbmc), points = head(VariableFeatures(pbmc), 10),
            repel = TRUE)

# %% scale: Scale each gene
#' Shifts every gene to mean 0 and variance 1 across cells, so highly expressed genes
#' do not dominate the PCA simply because their numbers are bigger.
pbmc <- ScaleData(pbmc, features = rownames(pbmc), verbose = FALSE)

# %% pca: Reduce dimensions with PCA
#' PCA summarizes the variable genes into a few axes (principal components) that hold
#' most of the variation. The elbow plot shows how much variation each component
#' explains; components after the bend add little and are mostly noise.
pbmc <- RunPCA(pbmc, features = VariableFeatures(pbmc), verbose = FALSE)
ElbowPlot(pbmc)

# %% neighbors: Build the neighbor graph
#' Each cell is linked to the cells most similar to it in PCA space. Clustering and
#' UMAP both work from this graph. \`n_pcs\` is how many components to trust (read it
#' off the elbow plot); \`k_neighbors\` is how many neighbors each cell gets.
n_pcs <- 10        #| 2..50 step 1 | Number of principal components used
k_neighbors <- 20  #| 5..100 step 5 | Neighbors per cell; larger gives broader, smoother groups
pbmc <- FindNeighbors(pbmc, dims = 1:n_pcs, k.param = k_neighbors, verbose = FALSE)

# %% cluster: Cluster the cells
#' Groups of cells that are densely linked in the graph become clusters (Louvain
#' algorithm). \`resolution\` sets how finely the graph is cut: higher gives more,
#' smaller clusters. There is no single correct value; it depends on the question.
resolution <- 0.5  #| 0.1..2 step 0.1 | Higher values give more clusters
pbmc <- FindClusters(pbmc, resolution = resolution, verbose = FALSE)
table(cluster = Idents(pbmc))

# %% umap: Draw the UMAP
#' UMAP places cells in two dimensions so that neighbors in the graph stay close.
#' Each dot is a cell, colored by cluster. Which cells sit together is meaningful;
#' the distance between far-apart clusters and the size of a cluster on the page are not.
pbmc <- RunUMAP(pbmc, dims = 1:n_pcs, verbose = FALSE)
DimPlot(pbmc, reduction = "umap", label = TRUE)

# %% markers: Find marker genes for each cluster
#' For each cluster, tests every gene for higher expression inside the cluster than in
#' all other cells (Wilcoxon rank-sum test). \`avg_log2FC\` is the size of the difference,
#' \`pct.1\` and \`pct.2\` are the fractions of cells expressing the gene inside and outside
#' the cluster, and \`p_val_adj\` is the p-value corrected for testing many genes.
#' The top genes are what you use to name each cluster's cell type.
#' Seurat runs the test with the \`presto\` package when it is installed. Without it, it
#' falls back to base R's \`wilcox.test\`, which in R 4.6 returns exactly 0 for any p-value
#' below about 1e-16, so the strongest markers can no longer be ranked. The browser
#' version cannot load \`presto\`, so it shows that warning; the installed app has it.
top_n <- 5  #| 1..20 step 1 | Marker genes shown per cluster
if (!requireNamespace("presto", quietly = TRUE)) warning("presto is not available here, so p-values below about 1e-16 are reported as 0 and the order of the strongest markers within a cluster is not reliable. avg_log2FC, pct.1 and pct.2 are unaffected.")
markers <- FindAllMarkers(pbmc, only.pos = TRUE, verbose = FALSE)
top_markers <- do.call(rbind, lapply(split(markers, markers$cluster), head, top_n))
print(top_markers[, c("cluster", "gene", "avg_log2FC", "pct.1", "pct.2", "p_val_adj")],
      row.names = FALSE)
`,s=String.raw`-?\d+(?:\.\d+)?`,c=new RegExp(String.raw`^(?<name>\w+) <- (?<value>${s})\s+`+String.raw`#\| (?<min>${s})\.\.(?<max>${s}) step (?<step>${s}) \| (?<label>.+)$`);function l(e){let[,...t]=e.split(/^# %% (\w+): (.+)$/m),n=[];for(let e=0;e<t.length;e+=3){let r=t[e+2].replace(/^\n+|\n+$/g,``).split(`
`),i=r.findIndex(e=>!e.startsWith(`#'`)),a=i===-1?r.length:i;n.push({id:t[e],title:t[e+1],notes:r.slice(0,a).map(e=>e.slice(2).trim()).join(`
`),code:r.slice(a).join(`
`).trim()})}return n}function u(e){return e.split(`
`).filter(e=>e.includes(`#|`)).map(e=>{let t=c.exec(e)?.groups;if(!t)throw Error(`malformed slider annotation: ${JSON.stringify(e)}`);let{name:n,label:r,...i}=t;return{name:n,label:r,value:+i.value,min:+i.min,max:+i.max,step:+i.step}})}function d(e,t,n){let r=u(e).find(e=>e.name===t);if(!r)throw Error(`no tunable value named '${t}' in this cell`);if(n<r.min||n>r.max)throw Error(`${t} must be between ${r.min} and ${r.max}`);return e.split(`
`).map(e=>c.exec(e)?.groups?.name===t?e.replace(RegExp(`^(\\w+ <- )${s}`),`$1${n}`):e).join(`
`)}function f(e,t){for(let[n,r]of Object.entries(t)){let t=RegExp(`^${n.replace(/[.*+?^${}()|[\]\\]/g,`\\$&`)} <- .*$`,`m`),i=e.find(e=>t.test(e.code));if(!i)throw Error(`this workflow has no line that sets '${n}'`);i.code=i.code.replace(t,()=>`${n} <- ${r}`)}}async function p(e){let t=[],n=``;for(let r of e){let e=await crypto.subtle.digest(`SHA-256`,new TextEncoder().encode(`${n}\0${r.code}`));n=Array.from(new Uint8Array(e),e=>e.toString(16).padStart(2,`0`)).join(``).slice(0,16),t.push(n)}return t}var m=e=>e.toLocaleString(`en-US`);function h(e){let t=new Map;for(let n of e)t.set(n.before,(t.get(n.before)??0)+n.n);let n=new Map,r=new Map;for(let i of e)i.n<.1*t.get(i.before)||(n.has(i.before)||n.set(i.before,new Map),n.get(i.before).set(i.after,i.n),r.set(i.after,[...r.get(i.after)??[],i.before]));let i=[];for(let[e,t]of n){let[n]=t.keys();if(t.size>1){let n=[...t].map(([e,t])=>`${e} (${m(t)} cells)`).join(` and `);i.push(`Cluster ${e} split into ${n}`)}else r.get(n).length===1&&n!==e&&i.push(`Cluster ${e} is now numbered ${n}`)}for(let[e,t]of r)t.length>1&&i.push(`Clusters ${t.join(` and `)} merged into ${e}`);let a=[...new Set(e.map(e=>e.after))].filter(e=>!r.has(e)).sort();for(let t of a){let n=e.filter(e=>e.after===t),r=n.reduce((e,t)=>t.n>e.n?t:e);i.push(`New cluster ${t} (${m(n.reduce((e,t)=>e+t.n,0))} cells), mostly from cluster ${r.before}`)}return i}function g(e){let t=[];for(let[n,r]of Object.entries(e)){for(let[e,[i,a]]of[[`cells`,r.cells],[`genes`,r.features]]){if(i===a)continue;let r=a<i?`removed`:`added`;t.push(`${n}: ${m(i)} → ${m(a)} ${e} (${m(Math.abs(a-i))} ${r})`)}let e=new Set(r.moves.map(e=>e.before)).size,i=new Set(r.moves.map(e=>e.after)).size;e>1&&i>1&&(e!==i&&t.push(`${n}: ${e} → ${i} clusters`),t.push(...h(r.moves)))}return t.length?t:[`No change in cells, genes or clusters.`]}function _(e,t){let n=Object.entries(t.packages).map(([e,t])=>`${e} ${t}`).join(`, `),r=[`# Exported from seq-tutor. ${t.r}; ${n}\n# Run from the repository root.`];for(let t of e){let e=t.notes.split(`
`).filter(Boolean).map(e=>`#' ${e}\n`).join(``);r.push(`# %% ${t.id}: ${t.title}\n${e}set.seed(42)\n${t.code}`)}return r.join(`

`)+`
`}var v=`https://webr.r-wasm.org/v0.6.1/webr.mjs`,y=`data/pbmc3k/filtered_gene_bc_matrices/hg19`,b=[`matrix.mtx`,`genes.tsv`,`barcodes.tsv`].map(e=>`${y}/${e}`),x=`/tmp/plots`,S=`data/yours`,C=e=>new TextEncoder().encode(e),w=e=>window.dispatchEvent(new CustomEvent(`seqtutor-status`,{detail:e})),T=(e=[])=>e.filter(e=>e.result.ok).map(e=>e.key),E=new Set([`markers`]),D=(e=[])=>T(e.filter(e=>!E.has(e.cell_id))).at(-1),O=null;function k(){return O??=(async()=>{w(`Starting R in your browser…`);let e=new(await(import(v))).WebR;await e.init(),await e.installPackages([`jsonlite`],{quiet:!0}),await e.FS.writeFile(`/tmp/worker.R`,C(`# Persistent R worker. Reads one JSON request per line on stdin and answers
# with one marked JSON line on stdout. States (the variables left behind by a
# cell) are kept in memory, keyed by the cell's content-addressed key.
# The browser version sources this same file with SEQTUTOR_EMBEDDED set and
# calls handle() directly, so both versions run cells with identical code.

suppressPackageStartupMessages(library(jsonlite))

# Embedded, SEQTUTOR_EMBEDDED is the folder holding this file and its siblings.
here <- if (exists("SEQTUTOR_EMBEDDED")) SEQTUTOR_EMBEDDED else
  dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))
source(file.path(here, "intake.R"))

MARK <- "\\x1eSEQTUTOR "
MAX_LEVELS <- 30      # more distinct values than this means "identifier-like"
MIN_N_QUANTILES <- 20 # below this, quantiles are close to single observations
states <- new.env()


run <- function(req) {
  if (is.null(req$parent)) {
    env <- new.env(parent = globalenv())
  } else {
    parent <- states[[req$parent]]
    if (is.null(parent)) stop("parent state ", req$parent, " is not in memory")
    # Shallow copy: objects are shared until a cell modifies its own binding.
    env <- list2env(as.list(parent, all.names = TRUE), parent = globalenv())
  }

  png(file.path(req$outdir, paste0(req$key, "-%02d.png")),
      width = 1400, height = 1000, res = 160)
  device <- dev.cur()
  notes <- character()
  error <- NULL
  if (isNamespaceLoaded("ggplot2")) ggplot2::set_last_plot(NULL)
  set.seed(req$seed)
  output <- capture.output(tryCatch(
    withCallingHandlers(
      for (expr in parse(text = req$code)) {
        value <- withVisible(eval(expr, env))
        if (value$visible) print(value$value)
      },
      warning = function(w) {
        notes <<- c(notes, paste("Warning:", conditionMessage(w)))
        invokeRestart("muffleWarning")
      },
      message = function(m) {
        notes <<- c(notes, sub("\\n$", "", conditionMessage(m)))
        invokeRestart("muffleMessage")
      }
    ),
    error = function(e) error <<- conditionMessage(e)
  ))
  dev.off(device)

  plots <- list.files(req$outdir, pattern = paste0("^", req$key, "-\\\\d+\\\\.png$"),
                      full.names = TRUE)
  if (is.null(error)) states[[req$key]] <- env
  list(ok = is.null(error), output = paste(output, collapse = "\\n"),
       notes = I(notes), error = error, plots = I(plots), figures = describe_figures())
}

# What the last ggplot drawn in this cell is made of: layer types, axis labels and
# number of points. No data values, so it is safe to show to the tutor.
describe_figures <- function() {
  plot <- if (isNamespaceLoaded("ggplot2")) ggplot2::last_plot()
  if (is.null(plot)) return(list())
  panels <- if (inherits(plot, "patchwork")) c(plot$patches$plots, list(plot)) else list(plot)
  lapply(panels, function(panel) list(
    layers = I(unname(vapply(panel$layers, function(layer) class(layer$geom)[1], ""))),
    labels = Filter(function(label) is.character(label) && length(label) == 1 && nzchar(label),
                    as.list(ggplot2::get_labs(panel))),
    n = if (is.data.frame(panel$data)) nrow(panel$data) else NULL
  ))
}

# Plain-text help page for a function, from the packages attached in this process.
docs <- function(req) {
  found <- do.call(utils::help, list(topic = req$topic, package = req$package))
  if (length(found) == 0) stop("no documentation found for ", req$topic)
  page <- capture.output(tools::Rd2txt(utils:::.getHelpFile(found[1]),
                                       options = list(underline_titles = FALSE)))
  list(text = paste(page, collapse = "\\n"))
}

describe_column <- function(x) {
  n_missing <- sum(is.na(x))
  if (is.numeric(x)) {
    out <- list(type = "numeric", n = length(x), n_missing = n_missing,
                mean = mean(x, na.rm = TRUE), sd = sd(x, na.rm = TRUE))
    if (sum(!is.na(x)) >= MIN_N_QUANTILES) {
      probs <- c(0.05, 0.25, 0.5, 0.75, 0.95)
      out$quantiles <- as.list(setNames(quantile(x, probs, na.rm = TRUE, names = FALSE),
                                        paste0("p", probs * 100)))
    }
    return(out)
  }
  counts <- table(as.character(x))
  out <- list(type = "categorical", n = length(x), n_missing = n_missing,
              n_levels = length(counts))
  if (length(counts) <= MAX_LEVELS) out$levels <- as.list(counts)
  out
}

# Values that identify single observations: they must never leave the machine.
private_tokens <- function(table) {
  ids <- if (.row_names_info(table) > 0) rownames(table) else character()
  for (column in table) {
    if (!is.numeric(column) && length(unique(column)) > MAX_LEVELS) {
      ids <- c(ids, as.character(unique(column)))
    }
  }
  ids
}

describe <- function(req) {
  env <- states[[req$key]]
  if (is.null(env)) stop("state ", req$key, " is not in memory")
  variables <- list()
  tokens <- character()
  features <- character() # gene names are not private, even in a long column
  for (name in ls(env)) {
    x <- env[[name]]
    info <- list(class = class(x)[1], dim = I(if (is.null(dim(x))) length(x) else dim(x)))
    table <- if (inherits(x, "Seurat")) x@meta.data else if (is.data.frame(x)) x
    if (!is.null(table)) {
      info$columns <- lapply(table, describe_column)
      tokens <- c(tokens, private_tokens(table))
    }
    if (inherits(x, "Seurat")) {
      tokens <- c(tokens, colnames(x))
      features <- c(features, rownames(x))
    }
    variables[[name]] <- info
  }
  list(variables = variables, private_tokens = I(setdiff(unique(tokens), features)))
}

# For each Seurat object present in both states: size before and after, and how
# many cells moved from each old identity (cluster) to each new one.
compare <- function(req) {
  before <- states[[req$before]]
  after <- states[[req$after]]
  if (is.null(before) || is.null(after)) stop("a state to compare is not in memory")
  out <- setNames(list(), character()) # named, so it is a JSON object even when empty
  for (name in intersect(ls(before), ls(after))) {
    x <- before[[name]]
    y <- after[[name]]
    if (!inherits(x, "Seurat") || !inherits(y, "Seurat")) next
    shared <- intersect(colnames(x), colnames(y))
    moves <- as.data.frame(table(before = SeuratObject::Idents(x)[shared],
                                 after = SeuratObject::Idents(y)[shared]),
                           stringsAsFactors = FALSE, responseName = "n")
    out[[name]] <- list(cells = c(ncol(x), ncol(y)), features = c(nrow(x), nrow(y)),
                        moves = moves[moves$n > 0, ])
  }
  out
}

versions <- function(req) {
  list(r = R.version.string,
       packages = lapply(sessionInfo()$otherPkgs, function(p) p$Version))
}

# Drop every state not named in req$keys. States of a scaled Seurat object are
# hundreds of MB each, and a browser tab has a few GB in total.
keep <- function(req) {
  dropped <- setdiff(ls(states), unlist(req$keys))
  rm(list = dropped, envir = states)
  gc()
  list(dropped = length(dropped))
}

ops <- list(run = run, describe = describe, compare = compare, versions = versions,
            docs = docs, keep = keep, inspect = inspect,
            has = function(req) list(has = !is.null(states[[req$key]])))

# One JSON request in, one JSON reply out.
handle <- function(line) {
  req <- fromJSON(line, simplifyVector = FALSE)
  result <- tryCatch(ops[[req$op]](req),
                     error = function(e) list(ok = FALSE, error = conditionMessage(e)))
  as.character(toJSON(result, auto_unbox = TRUE, null = "null", digits = NA))
}

if (!exists("SEQTUTOR_EMBEDDED")) {
  requests <- file("stdin", "r")
  while (length(line <- readLines(requests, n = 1)) == 1) {
    cat(MARK, handle(line), "\\n", sep = "")
    flush(stdout())
  }
}
`)),await e.FS.writeFile(`/tmp/intake.R`,C(`# Data intake: look at a file or folder and report what it is, how that was
# decided, what the workflow will do with it, and what is missing and why.
# Sourced by worker.R; nothing here changes the data.

TENX <- list(
  matrix = list(files = c("matrix.mtx", "matrix.mtx.gz"),
                why = "the counts themselves, one row per gene and one column per cell"),
  barcodes = list(files = c("barcodes.tsv", "barcodes.tsv.gz"),
                  why = "the cell barcodes that label the matrix columns"),
  features = list(files = c("features.tsv", "features.tsv.gz", "genes.tsv", "genes.tsv.gz"),
                  why = "the gene names that label the matrix rows")
)
MAX_DEPTH <- 3 # how far below a folder to look for 10x folders

r_string <- function(x) encodeString(x, quote = '"')
n <- function(x) format(x, big.mark = ",", scientific = FALSE)

# One report shape for every outcome. \`settings\` are lines the workflow sets
# (name -> R code); \`questions\` each carry why they are asked.
report <- function(kind, label, supported = FALSE, evidence = character(), facts = character(),
                   cautions = character(), next_step = "", settings = list(), questions = list()) {
  list(kind = kind, label = label, supported = supported, evidence = I(evidence),
       facts = I(facts), cautions = I(cautions), next_step = next_step,
       settings = if (length(settings)) settings else setNames(list(), character()),
       questions = questions)
}

unsupported <- function(kind, label, evidence, next_step) {
  report(kind, label, evidence = evidence, next_step = next_step)
}

tenx_parts <- function(dir) {
  vapply(TENX, function(part) {
    found <- part$files[file.exists(file.path(dir, part$files))]
    if (length(found)) found[1] else NA_character_
  }, "")
}

# Folders at or below \`dir\` that hold a 10x matrix file.
tenx_dirs <- function(dir) {
  dirs <- c(dir, list.dirs(dir, recursive = TRUE))
  depth <- lengths(strsplit(sub(dir, "", dirs, fixed = TRUE), "/", fixed = TRUE))
  dirs <- unique(dirs[depth <= MAX_DEPTH + 1])
  dirs[vapply(dirs, function(d) !is.na(tenx_parts(d)[["matrix"]]), TRUE)]
}

# What a genes-by-cells count matrix tells us, and the settings that follow from it.
describe_counts <- function(counts) {
  genes <- rownames(counts)
  values <- if (methods::is(counts, "sparseMatrix")) counts@x else as.vector(counts)
  out <- list(facts = sprintf("%s cells and %s genes", n(ncol(counts)), n(nrow(counts))),
              cautions = character(), settings = list())
  if (any(values != round(values))) {
    out$cautions <- c(out$cautions, paste(
      "The values are not whole numbers, so this looks already normalized.",
      "The workflow expects raw counts and normalizes them itself; results from normalized input are not reliable."))
  } else {
    out$facts <- c(out$facts, "Values are whole numbers: raw counts, as the workflow expects")
  }
  if (any(startsWith(genes, "MT-"))) {
    out$facts <- c(out$facts, "Mitochondrial genes are named MT-..., the human convention")
    out$settings$mito_pattern <- r_string("^MT-")
  } else if (any(startsWith(genes, "mt-"))) {
    out$facts <- c(out$facts, "Mitochondrial genes are named mt-..., the mouse convention")
    out$settings$mito_pattern <- r_string("^mt-")
  } else {
    ids <- if (mean(grepl("^ENS[A-Z]*G[0-9]+", genes)) > 0.5) "The genes are Ensembl IDs, not symbols. " else ""
    out$cautions <- c(out$cautions, paste0(
      ids, "No gene name starts with MT- or mt-, so the percentage of mitochondrial reads ",
      "will be 0 for every cell and the mitochondrial filter will remove nothing."))
  }
  out
}

counts_report <- function(kind, label, counts, load_code, evidence, cautions = character()) {
  described <- describe_counts(counts)
  report(kind, label, supported = TRUE, evidence = evidence, facts = described$facts,
         cautions = c(cautions, described$cautions),
         next_step = "I can run the single-cell workflow on this. The first step will show the exact code that loads it.",
         settings = c(list(counts = load_code), described$settings))
}

inspect_tenx <- function(dir, evidence = character()) {
  parts <- tenx_parts(dir)
  found <- paste(parts[!is.na(parts)], collapse = ", ")
  if (anyNA(parts)) {
    missing <- names(parts)[is.na(parts)]
    need <- vapply(missing, function(m) sprintf("%s (%s)", TENX[[m]]$files[1], TENX[[m]]$why), "")
    return(unsupported("10x_incomplete", "An incomplete 10x Genomics folder",
      c(evidence, paste("Found", found)),
      paste0("This is a 10x count folder with a file missing. I need ",
             paste(need, collapse = " and "),
             ". Without it the counts cannot be matched to genes and cells. ",
             "Put it in the same folder and inspect again.")))
  }
  counts <- Seurat::Read10X(dir)
  code <- sprintf("Read10X(%s)", r_string(dir))
  cautions <- character()
  if (is.list(counts)) { # several kinds of measurement in one run
    others <- setdiff(names(counts), "Gene Expression")
    cautions <- sprintf("This run also measured %s. Only gene expression is used.",
                        paste(others, collapse = ", "))
    counts <- counts[["Gene Expression"]]
    code <- paste0(code, '[["Gene Expression"]]')
  }
  counts_report("10x_mtx", "A 10x Genomics count folder (single-cell RNA-seq)", counts, code,
                c(evidence, paste("Found the three files a 10x count folder has:", found)), cautions)
}

inspect_dir <- function(dir) {
  found <- tenx_dirs(dir)
  relative <- sub("^/", "", sub(dir, "", found, fixed = TRUE))
  if (length(found) == 1) {
    inside <- if (nzchar(relative)) paste("Found a 10x count folder inside it, at", relative)
    return(inspect_tenx(found, inside))
  }
  if (length(found) > 1) {
    return(report("10x_samples", sprintf("%d 10x Genomics samples", length(found)),
      evidence = sprintf("Found %d folders that each hold a 10x count matrix", length(found)),
      questions = list(list(
        id = "sample", ask = "Which sample do you want to analyse?",
        why = paste("The workflow analyses one sample at a time. Analysing several together needs",
                    "an integration step that removes differences between runs, which is not built yet."),
        options = lapply(seq_along(found), function(i) list(label = relative[i], path = found[i]))))))
  }
  files <- list.files(dir, recursive = TRUE)
  if (any(grepl("\\\\.(fastq|fq)(\\\\.gz)?$", files, ignore.case = TRUE))) return(inspect_reads(dir, "fastq"))
  shown <- paste(utils::head(files, 8), collapse = ", ")
  unsupported("unknown", "A folder I do not recognise",
    if (length(files)) sprintf("It holds %s files, such as: %s", n(length(files)), shown) else "The folder is empty",
    paste("I looked for a 10x count folder (matrix.mtx, barcodes.tsv and features.tsv or genes.tsv,",
          "optionally .gz) and for sequencing reads, and found neither.",
          "Point me at the folder that holds the matrix files, or at a single data file."))
}

inspect_reads <- function(path, kind) {
  if (kind == "fastq") {
    return(unsupported("fastq", "Raw sequencing reads (FASTQ)",
      "The files end in .fastq or .fq: one record per read, straight from the sequencer",
      paste("Reads have to be turned into counts before this analysis: each read is matched to the",
            "gene it came from and the reads per gene (and per cell) are counted.",
            "That step is not built here yet. For 10x single-cell data it is done by Cell Ranger or",
            "STARsolo; their output folder (filtered_feature_bc_matrix) is what I can load.")))
  }
  unsupported("alignments", "Aligned reads (BAM or CRAM)",
    "The file ends in .bam or .cram: reads already placed on the genome",
    paste("The reads are aligned but not yet counted per gene. That counting step is not built here.",
          "If this came from Cell Ranger, the folder next to it named filtered_feature_bc_matrix is what I can load."))
}

inspect_rds <- function(path) {
  x <- readRDS(path)
  is_matrix <- is.matrix(x) || methods::is(x, "sparseMatrix")
  if (is_matrix && !is.null(rownames(x))) {
    return(counts_report("matrix_rds", "A genes-by-cells matrix saved from R", x,
      sprintf("readRDS(%s)", r_string(path)),
      sprintf("readRDS gives a %s with gene names on the rows", class(x)[1])))
  }
  if (!inherits(x, "Seurat")) {
    return(unsupported("r_object", sprintf("An R object of class %s", class(x)[1]),
      "The file is an .rds file, R's format for one saved object",
      "I can load a Seurat object or a genes-by-cells count matrix from an .rds file. This is neither."))
  }
  layers <- SeuratObject::Layers(x)
  evidence <- sprintf("readRDS gives a Seurat object (assay %s, layers: %s)",
                      SeuratObject::DefaultAssay(x), paste(layers, collapse = ", "))
  if (!"counts" %in% layers) {
    why <- if (any(startsWith(layers, "counts."))) {
      "Its counts are split into several layers, one per sample, which means several samples that would need integration (not built yet)."
    } else {
      "It has no raw counts layer, and the workflow starts from raw counts."
    }
    return(unsupported("seurat_rds", "A saved Seurat object I cannot start from", evidence, why))
  }
  counts_report("seurat_rds", "A saved Seurat object (single-cell RNA-seq)",
    SeuratObject::GetAssayData(x, layer = "counts"),
    sprintf('SeuratObject::GetAssayData(readRDS(%s), layer = "counts")', r_string(path)), evidence,
    "The workflow restarts from the raw counts, so clusters, labels and other annotations saved in the object are not carried over.")
}

inspect_hdf5 <- function(path) {
  if (grepl("\\\\.h5ad$", path, ignore.case = TRUE)) {
    return(unsupported("h5ad", "An AnnData file (.h5ad), the Python single-cell format",
      "The file ends in .h5ad and starts with the HDF5 signature",
      paste("Reading .h5ad into R is not built yet. In Python,",
            "scanpy can export it as a 10x folder, which I can load.")))
  }
  evidence <- "The file ends in .h5 and starts with the HDF5 signature: 10x Genomics' single-file count format"
  if (!requireNamespace("hdf5r", quietly = TRUE)) {
    return(unsupported("10x_h5", "A 10x Genomics .h5 count file", evidence,
      'Reading it needs the R package hdf5r, which is not installed. Run install.packages("hdf5r") in R, then inspect again.'))
  }
  counts <- Seurat::Read10X_h5(path)
  code <- sprintf("Read10X_h5(%s)", r_string(path))
  if (is.list(counts)) {
    counts <- counts[["Gene Expression"]]
    code <- paste0(code, '[["Gene Expression"]]')
  }
  counts_report("10x_h5", "A 10x Genomics .h5 count file (single-cell RNA-seq)", counts, code, evidence)
}

inspect_table <- function(path) {
  sep <- if (grepl("\\\\.csv(\\\\.gz)?$", path, ignore.case = TRUE)) "," else "\\t"
  read <- function(...) utils::read.table(path, sep = sep, header = TRUE, check.names = FALSE,
                                          quote = "\\"", comment.char = "", ...)
  top <- tryCatch(read(nrows = 200), error = function(e) NULL)
  named_rows <- !is.null(top) && .row_names_info(top) > 0 # header one shorter than the rows
  values <- if (is.null(top) || named_rows) top else top[-1]
  is_counts <- !is.null(top) && ncol(values) >= 2 && all(vapply(values, is.numeric, TRUE)) &&
    (named_rows || (!is.numeric(top[[1]]) && !anyDuplicated(top[[1]])))
  if (!is_counts) {
    return(unsupported("unknown", "A text table I do not recognise",
      sprintf("Read as %s-separated text", if (sep == ",") "comma" else "tab"),
      "I expected a count table: gene names in the first column, then one column of numbers per sample or per cell."))
  }
  rows <- length(readLines(path)) - 1
  whole <- all(as.matrix(values) == round(as.matrix(values)))
  load_code <- sprintf(
    'Matrix::Matrix(as.matrix(read.table(%s, sep = %s, header = TRUE, row.names = 1, check.names = FALSE, quote = "\\\\"", comment.char = "")), sparse = TRUE)',
    r_string(path), r_string(sep))
  guess <- if (ncol(values) <= 100) "With this few columns it is probably bulk RNA-seq." else
    "With this many columns it is probably single-cell."
  report("count_table", "A count table (genes in rows)",
    evidence = sprintf("Gene names in the first column, then %s numeric columns", n(ncol(values))),
    facts = c(sprintf("%s genes and %s columns", n(rows), n(ncol(values))),
              if (whole) "Values are whole numbers: raw counts" else "Values are not whole numbers: already normalized or transformed"),
    questions = list(list(
      id = "columns", ask = paste("Is each column a single cell or a whole sample?", guess),
      why = paste("The table looks the same either way, but the analysis is different: single cells are",
                  "clustered to find cell types, while bulk samples are compared between conditions."),
      options = list(
        list(label = "Each column is a cell", settings = list(counts = load_code)),
        list(label = "Each column is a sample (bulk RNA-seq)", stop = paste(
          "A bulk RNA-seq workflow (differential expression between conditions) is not built yet.",
          "When it is, it will also ask for a sample sheet: a small table saying which condition each",
          "column belongs to, because the count table alone does not say which samples to compare.")))))) 
}

inspect <- function(req) {
  path <- normalizePath(path.expand(req$path), mustWork = FALSE)
  if (!file.exists(path)) stop("there is no file or folder at ", path)
  if (dir.exists(path)) return(inspect_dir(path))
  name <- tolower(basename(path))
  signature <- readBin(path, "raw", 8)
  if (basename(path) %in% unlist(lapply(TENX, \`[[\`, "files"))) return(inspect_dir(dirname(path)))
  if (identical(signature, as.raw(c(0x89, 0x48, 0x44, 0x46, 0x0d, 0x0a, 0x1a, 0x0a)))) return(inspect_hdf5(path))
  if (grepl("\\\\.rds$", name)) return(inspect_rds(path))
  if (grepl("\\\\.(fastq|fq)(\\\\.gz)?$", name)) return(inspect_reads(path, "fastq"))
  if (grepl("\\\\.(bam|cram)$", name)) return(inspect_reads(path, "alignments"))
  if (grepl("\\\\.(csv|tsv|txt)(\\\\.gz)?$", name)) return(inspect_table(path))
  unsupported("unknown", "A file I do not recognise", sprintf("The file is named %s", basename(path)),
    paste("I can load a 10x count folder, a 10x .h5 file, a Seurat object or count matrix saved as .rds,",
          "or a count table (.csv, .tsv, .txt)."))
}
`)),await e.evalRVoid(`dir.create("${x}"); SEQTUTOR_EMBEDDED <- "/tmp"; source("/tmp/worker.R")`),w(`Loading the demo data…`),await e.evalRVoid(`dir.create("${y}", recursive = TRUE)`);for(let t of b){let n=await fetch(t);if(!n.ok)throw Error(`could not load ${t} (${n.status})`);await e.FS.writeFile(t,new Uint8Array(await n.arrayBuffer()))}for(let[t,n]of Object.entries(await i(`files`)??{}))await A(e,t,n);return e})(),O.catch(()=>{O=null}),O}async function A(e,t,n){await e.evalRVoid(`dir.create(${JSON.stringify(t.slice(0,t.lastIndexOf(`/`)))}, recursive = TRUE, showWarnings = FALSE)`),await e.FS.writeFile(t,n)}async function j(e){let t=await k(),n=await i(`files`)??{},r=`files-${new Set(Object.keys(n).map(e=>e.split(`/`)[2])).size+1}`,o=e.map(e=>e.webkitRelativePath||`${r}/${e.name}`);for(let[r,i]of e.entries()){w(`Reading ${i.name} (${r+1} of ${e.length})…`);let a=`${S}/${o[r]}`;n[a]=new Uint8Array(await i.arrayBuffer()),await A(t,a,n[a])}return await a(`files`,n),`${S}/${e.length===1?o[0]:o[0].split(`/`)[0]}`}async function M(e){let t=await k();return await t.FS.writeFile(`/tmp/request.json`,C(JSON.stringify(e))),JSON.parse(await t.evalRString(`handle(readLines("/tmp/request.json", warn = FALSE))`))}var N=async e=>(await M({op:`has`,key:e})).has;async function P(e){let t=[...e.matchAll(/\blibrary\((\w+)\)|\b(\w+)::/g)].map(e=>e[1]??e[2]);if(t.length===0)return;let n=await k(),r=`c(${t.map(e=>JSON.stringify(e)).join(`, `)})`,i=(await n.evalRString(`paste(setdiff(${r}, rownames(installed.packages())), collapse = " ")`)).split(` `).filter(Boolean);i.length!==0&&(w(`Downloading ${i.join(`, `)} and what it needs. The first visit is the slowest…`),await n.installPackages(i,{quiet:!0}))}var F=e=>new Promise((t,n)=>{let r=new FileReader;r.onload=()=>t(r.result),r.onerror=()=>n(r.error),r.readAsDataURL(new Blob([e],{type:`image/png`}))});async function I(e,t,n){await P(n);let r=await M({op:`run`,key:e,parent:t,code:n,outdir:x,seed:42}),i=await k(),a=await Promise.all((r.plots??[]).map(async e=>F(await i.FS.readFile(e))));return await i.evalRVoid(`unlink(list.files("${x}", full.names = TRUE))`),{ok:!1,output:``,notes:[],error:null,...r,plots:a}}var L=new Map(l(o).map(e=>[e.id,e.code])),R=new Map,z=null;async function B(){let e=await fetch(`demo.json`).catch(()=>null);return e?.ok?e.json():void 0}var V=()=>z??=(async()=>await i(`session`)??await B()??{branches:{main:l(`# Single-cell RNA-seq with Seurat, on the public PBMC3k dataset (10x Genomics).
# Follows the official Seurat guided clustering tutorial; at the default values it
# must reproduce that tutorial's numbers (tests/test_recipe.py).
# Run from the repository root: Rscript recipes/scrna_seurat.R

# %% load: Load the count matrix
#' A 10x run gives three files: the counts (\`matrix.mtx\`), the gene names and the cell
#' barcodes. \`Read10X\` joins them into one genes-by-cells matrix of raw counts.
#' \`CreateSeuratObject\` wraps that matrix and drops genes seen in very few cells and
#' barcodes with very few genes, which are mostly empty droplets.
library(Seurat)
counts <- Read10X("data/pbmc3k/filtered_gene_bc_matrices/hg19")
min_cells <- 3       #| 0..50 step 1 | Keep genes detected in at least this many cells
min_features <- 200  #| 0..1000 step 50 | Keep cells with at least this many detected genes
pbmc <- CreateSeuratObject(counts, project = "pbmc3k",
                           min.cells = min_cells, min.features = min_features)
pbmc

# %% qc: Measure cell quality
#' Three numbers per cell: how many genes were detected (\`nFeature_RNA\`), how many
#' molecules were counted (\`nCount_RNA\`), and what percentage of them came from
#' mitochondrial genes (\`percent.mt\`, genes whose names match \`mito_pattern\`: \`MT-\` in
#' human, \`mt-\` in mouse).
#' Each violin shows the spread of one number over all cells. A broken or dying cell
#' loses cytoplasmic RNA, so it shows few genes and a high mitochondrial percentage.
mito_pattern <- "^MT-"
pbmc[["percent.mt"]] <- PercentageFeatureSet(pbmc, pattern = mito_pattern)
VlnPlot(pbmc, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

# %% filter: Remove low-quality cells
#' Cells with very few genes are likely empty droplets or debris; cells with very many
#' are likely two cells captured together; a high mitochondrial percentage suggests a
#' damaged cell. These cut-offs are the tutorial's choices for this dataset: read them
#' off the violins above rather than reusing them on other data.
min_genes <- 200   #| 0..1000 step 50 | Remove cells with this many detected genes or fewer
max_genes <- 2500  #| 500..6000 step 100 | Remove cells with this many detected genes or more
max_mt <- 5        #| 0..30 step 0.5 | Remove cells at or above this mitochondrial percentage
keep <- pbmc$nFeature_RNA > min_genes & pbmc$nFeature_RNA < max_genes &
  pbmc$percent.mt < max_mt
if (!any(keep)) stop("This filter removes every cell: loosen the thresholds.")
pbmc <- pbmc[, keep]
table(kept = keep)

# %% normalize: Normalize for sequencing depth
#' Cells are sequenced to different depths, so raw counts are not comparable between
#' cells. Each count is divided by its cell's total, multiplied by the scale factor,
#' and log-transformed (log1p), which also tames the very large values.
scale_factor <- 10000  #| 1000..1000000 step 1000 | Every cell is rescaled to this total before the log
pbmc <- NormalizeData(pbmc, normalization.method = "LogNormalize",
                      scale.factor = scale_factor, verbose = FALSE)

# %% variable_genes: Find the most variable genes
#' Most genes vary little between cells and add only noise. This keeps the genes whose
#' variance is highest relative to what their average expression predicts ("vst").
#' In the plot each dot is a gene: x is average expression, y is that standardized
#' variance; the selected genes are in red and the ten most variable are labelled.
n_variable <- 2000  #| 500..5000 step 100 | How many variable genes to keep for PCA
pbmc <- FindVariableFeatures(pbmc, selection.method = "vst", nfeatures = n_variable,
                             verbose = FALSE)
LabelPoints(VariableFeaturePlot(pbmc), points = head(VariableFeatures(pbmc), 10),
            repel = TRUE)

# %% scale: Scale each gene
#' Shifts every gene to mean 0 and variance 1 across cells, so highly expressed genes
#' do not dominate the PCA simply because their numbers are bigger.
pbmc <- ScaleData(pbmc, features = rownames(pbmc), verbose = FALSE)

# %% pca: Reduce dimensions with PCA
#' PCA summarizes the variable genes into a few axes (principal components) that hold
#' most of the variation. The elbow plot shows how much variation each component
#' explains; components after the bend add little and are mostly noise.
pbmc <- RunPCA(pbmc, features = VariableFeatures(pbmc), verbose = FALSE)
ElbowPlot(pbmc)

# %% neighbors: Build the neighbor graph
#' Each cell is linked to the cells most similar to it in PCA space. Clustering and
#' UMAP both work from this graph. \`n_pcs\` is how many components to trust (read it
#' off the elbow plot); \`k_neighbors\` is how many neighbors each cell gets.
n_pcs <- 10        #| 2..50 step 1 | Number of principal components used
k_neighbors <- 20  #| 5..100 step 5 | Neighbors per cell; larger gives broader, smoother groups
pbmc <- FindNeighbors(pbmc, dims = 1:n_pcs, k.param = k_neighbors, verbose = FALSE)

# %% cluster: Cluster the cells
#' Groups of cells that are densely linked in the graph become clusters (Louvain
#' algorithm). \`resolution\` sets how finely the graph is cut: higher gives more,
#' smaller clusters. There is no single correct value; it depends on the question.
resolution <- 0.5  #| 0.1..2 step 0.1 | Higher values give more clusters
pbmc <- FindClusters(pbmc, resolution = resolution, verbose = FALSE)
table(cluster = Idents(pbmc))

# %% umap: Draw the UMAP
#' UMAP places cells in two dimensions so that neighbors in the graph stay close.
#' Each dot is a cell, colored by cluster. Which cells sit together is meaningful;
#' the distance between far-apart clusters and the size of a cluster on the page are not.
pbmc <- RunUMAP(pbmc, dims = 1:n_pcs, verbose = FALSE)
DimPlot(pbmc, reduction = "umap", label = TRUE)

# %% markers: Find marker genes for each cluster
#' For each cluster, tests every gene for higher expression inside the cluster than in
#' all other cells (Wilcoxon rank-sum test). \`avg_log2FC\` is the size of the difference,
#' \`pct.1\` and \`pct.2\` are the fractions of cells expressing the gene inside and outside
#' the cluster, and \`p_val_adj\` is the p-value corrected for testing many genes.
#' The top genes are what you use to name each cluster's cell type.
#' Seurat runs the test with the \`presto\` package when it is installed. Without it, it
#' falls back to base R's \`wilcox.test\`, which in R 4.6 returns exactly 0 for any p-value
#' below about 1e-16, so the strongest markers can no longer be ranked. The browser
#' version cannot load \`presto\`, so it shows that warning; the installed app has it.
top_n <- 5  #| 1..20 step 1 | Marker genes shown per cluster
if (!requireNamespace("presto", quietly = TRUE)) warning("presto is not available here, so p-values below about 1e-16 are reported as 0 and the order of the strongest markers within a cluster is not reliable. avg_log2FC, pct.1 and pct.2 are unaffected.")
markers <- FindAllMarkers(pbmc, only.pos = TRUE, verbose = FALSE)
top_markers <- do.call(rbind, lapply(split(markers, markers$cluster), head, top_n))
print(top_markers[, c("cluster", "gene", "avg_log2FC", "pct.1", "pct.2", "p_val_adj")],
      row.names = FALSE)
`)},runs:{},changes:{}})(),H=async()=>a(`session`,await V()),U=0;async function W(e,t,n,r={}){let i=e.activity??=[];U||=(i.at(-1)?.session??0)+1;let a=e.runs[t]?.find(e=>!e.result.ok)?.cell_id??null;i.push({session:U,at:new Date().toISOString(),branch:t,kind:n,...r,failed:a}),await H()}function G(e,t){if(!e.branches[t])throw Error(`no version named '${t}'`);return e.branches[t]}async function K(e,t=[],n=!1){let r=[],i=null,a=await p(e);for(let[o,s]of e.entries()){let e=a[o],c=R.has(e)&&await N(e);if(E.has(s.id)&&!n&&!c){let n=t.find(t=>t.key===e&&t.result.ok);n&&r.push({...n,reused:!0});break}c||(w(`Running: ${s.title}…`),R.set(e,await I(e,i,s.code)));let l=R.get(e);if(r.push({cell_id:s.id,key:e,result:l,reused:c}),!l.ok){R.delete(e);break}i=e}return r}async function q(e,t,n=!1){let r=D(e.runs[t]);e.runs[t]=await K(G(e,t),e.runs[t],n);let i=D(e.runs[t]);r&&i&&r!==i&&await N(r)&&(e.changes[t]=g(await M({op:`compare`,before:r,after:i}))),await J(e),await H()}async function J(e){let t=new Set(Object.values(e.runs).flatMap(e=>T(e)));await M({op:`keep`,keys:[...t]});for(let e of R.keys())t.has(e)||R.delete(e)}async function Y(e,t){let n=D(e.runs[t]);n&&!await N(n)&&await K(G(e,t),e.runs[t])}async function X(e,t){let n=G(e,t),r=await p(n),i=new Map((e.runs[t]??[]).map(e=>[e.cell_id,e]));return{branch:t,branches:Object.keys(e.branches),cells:n.map((e,t)=>{let n=i.get(e.id),a=n?.key===r[t]?n.result:null;return{...e,params:u(e.code),verified:L.get(e.id)===e.code,result:a,reused:!!a&&n.reused,waits:E.has(e.id)&&!a}}),idle:O===null,change:e.changes[t]??[],chat:[],tutor_ready:!1,activity:e.activity??[]}}var Z=Promise.resolve();async function Q(e,t){let n=new URL(e,location.href),r=await V(),i=t?.branch??n.searchParams.get(`branch`)??`main`,a=async(e=i)=>new Response(JSON.stringify(await X(r,e)));switch(n.pathname.slice(n.pathname.lastIndexOf(`/api/`))){case`/api/state`:return a();case`/api/run`:return await q(r,i,t?.all),await W(r,i,`run`),a();case`/api/edit`:{let e=G(r,i).find(e=>e.id===t.cell);if(!e)throw Error(`no cell named '${t.cell}'`);let n=t.code??d(e.code,t.param,t.value);u(n);let o=u(e.code).find(e=>e.name===t.param)?.value;return await Y(r,i),e.code=n,await q(r,i,E.has(e.id)),t.code===void 0?await W(r,i,`set`,{cell:e.id,param:t.param,before:o,after:t.value}):await W(r,i,`edit`,{cell:e.id}),a()}case`/api/fork`:{let e=t.name;if(r.branches[e])throw Error(`a version named '${e}' already exists`);return r.branches[e]=structuredClone(G(r,i)),r.runs[e]=[...r.runs[i]??[]],await W(r,e,`fork`,{source:i}),a(e)}case`/api/delete`:{let e=t.name;if(G(r,e),e===`main`||e===i)throw Error(`the main version cannot be deleted`);for(let t of[r.branches,r.runs,r.changes])delete t[e];return O&&await J(r),await W(r,i,`delete`,{name:e}),a()}case`/api/inspect`:{let e=t.files?await j(t.files):t.path;await P(`library(Seurat)`),w(`Looking at your data…`);let n=await M({op:`inspect`,path:e});if(!n.kind)throw Error(n.error);return new Response(JSON.stringify({...n,path:e}))}case`/api/load`:{let e=t.name.trim();if(!e||r.branches[e])throw Error(`choose another name: '${e}' is empty or already used`);let n=l(o);return f(n,t.settings),r.branches[e]=n,await q(r,e),await W(r,e,`load`),a(e)}case`/api/export`:return new Response(_(G(r,i),await M({op:`versions`})));case`/api/egress`:return new Response(`[]`);default:throw Error(`The tutor is not in the browser version yet. It is available in the installed app.`)}}function $(e,t){let n=Z.then(()=>Q(e,t));return Z=n.catch(()=>void 0),n}export{$ as call};