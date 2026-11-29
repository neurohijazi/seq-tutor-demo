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
#' mitochondrial genes (\`percent.mt\`, genes whose names start with \`MT-\`).
#' Each violin shows the spread of one number over all cells. A broken or dying cell
#' loses cytoplasmic RNA, so it shows few genes and a high mitochondrial percentage.
pbmc[["percent.mt"]] <- PercentageFeatureSet(pbmc, pattern = "^MT-")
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
`)}async function f(e){let t=[],n=``;for(let r of e){let e=await crypto.subtle.digest(`SHA-256`,new TextEncoder().encode(`${n}\0${r.code}`));n=Array.from(new Uint8Array(e),e=>e.toString(16).padStart(2,`0`)).join(``).slice(0,16),t.push(n)}return t}var p=e=>e.toLocaleString(`en-US`);function m(e){let t=new Map;for(let n of e)t.set(n.before,(t.get(n.before)??0)+n.n);let n=new Map,r=new Map;for(let i of e)i.n<.1*t.get(i.before)||(n.has(i.before)||n.set(i.before,new Map),n.get(i.before).set(i.after,i.n),r.set(i.after,[...r.get(i.after)??[],i.before]));let i=[];for(let[e,t]of n){let[n]=t.keys();if(t.size>1){let n=[...t].map(([e,t])=>`${e} (${p(t)} cells)`).join(` and `);i.push(`Cluster ${e} split into ${n}`)}else r.get(n).length===1&&n!==e&&i.push(`Cluster ${e} is now numbered ${n}`)}for(let[e,t]of r)t.length>1&&i.push(`Clusters ${t.join(` and `)} merged into ${e}`);let a=[...new Set(e.map(e=>e.after))].filter(e=>!r.has(e)).sort();for(let t of a){let n=e.filter(e=>e.after===t),r=n.reduce((e,t)=>t.n>e.n?t:e);i.push(`New cluster ${t} (${p(n.reduce((e,t)=>e+t.n,0))} cells), mostly from cluster ${r.before}`)}return i}function h(e){let t=[];for(let[n,r]of Object.entries(e)){for(let[e,[i,a]]of[[`cells`,r.cells],[`genes`,r.features]]){if(i===a)continue;let r=a<i?`removed`:`added`;t.push(`${n}: ${p(i)} → ${p(a)} ${e} (${p(Math.abs(a-i))} ${r})`)}let e=new Set(r.moves.map(e=>e.before)).size,i=new Set(r.moves.map(e=>e.after)).size;e>1&&i>1&&(e!==i&&t.push(`${n}: ${e} → ${i} clusters`),t.push(...m(r.moves)))}return t.length?t:[`No change in cells, genes or clusters.`]}function g(e,t){let n=Object.entries(t.packages).map(([e,t])=>`${e} ${t}`).join(`, `),r=[`# Exported from seq-tutor. ${t.r}; ${n}\n# Run from the repository root.`];for(let t of e){let e=t.notes.split(`
`).filter(Boolean).map(e=>`#' ${e}\n`).join(``);r.push(`# %% ${t.id}: ${t.title}\n${e}set.seed(42)\n${t.code}`)}return r.join(`

`)+`
`}var _=`https://webr.r-wasm.org/v0.6.1/webr.mjs`,v=`data/pbmc3k/filtered_gene_bc_matrices/hg19`,y=[`matrix.mtx`,`genes.tsv`,`barcodes.tsv`].map(e=>`${v}/${e}`),b=`/tmp/plots`,x=e=>new TextEncoder().encode(e),S=e=>window.dispatchEvent(new CustomEvent(`seqtutor-status`,{detail:e})),C=(e=[])=>e.filter(e=>e.result.ok).map(e=>e.key),w=null;function T(){return w??=(async()=>{S(`Starting R in your browser…`);let e=new(await(import(_))).WebR;await e.init(),await e.installPackages([`jsonlite`],{quiet:!0}),await e.FS.writeFile(`/tmp/worker.R`,x(`# Persistent R worker. Reads one JSON request per line on stdin and answers
# with one marked JSON line on stdout. States (the variables left behind by a
# cell) are kept in memory, keyed by the cell's content-addressed key.
# The browser version sources this same file with SEQTUTOR_EMBEDDED set and
# calls handle() directly, so both versions run cells with identical code.

suppressPackageStartupMessages(library(jsonlite))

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
            docs = docs, keep = keep,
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
`)),await e.evalRVoid(`dir.create("${b}"); SEQTUTOR_EMBEDDED <- TRUE; source("/tmp/worker.R")`),S(`Loading the demo data…`),await e.evalRVoid(`dir.create("${v}", recursive = TRUE)`);for(let t of y){let n=await fetch(t);if(!n.ok)throw Error(`could not load ${t} (${n.status})`);await e.FS.writeFile(t,new Uint8Array(await n.arrayBuffer()))}return e})(),w.catch(()=>{w=null}),w}async function E(e){let t=await T();return await t.FS.writeFile(`/tmp/request.json`,x(JSON.stringify(e))),JSON.parse(await t.evalRString(`handle(readLines("/tmp/request.json", warn = FALSE))`))}var D=async e=>(await E({op:`has`,key:e})).has;async function O(e){let t=[...e.matchAll(/\blibrary\((\w+)\)|\b(\w+)::/g)].map(e=>e[1]??e[2]);if(t.length===0)return;let n=await T(),r=`c(${t.map(e=>JSON.stringify(e)).join(`, `)})`,i=(await n.evalRString(`paste(setdiff(${r}, rownames(installed.packages())), collapse = " ")`)).split(` `).filter(Boolean);i.length!==0&&(S(`Downloading ${i.join(`, `)} and what it needs. The first visit is the slowest…`),await n.installPackages(i,{quiet:!0}))}var k=e=>new Promise((t,n)=>{let r=new FileReader;r.onload=()=>t(r.result),r.onerror=()=>n(r.error),r.readAsDataURL(new Blob([e],{type:`image/png`}))});async function A(e,t,n){await O(n);let r=await E({op:`run`,key:e,parent:t,code:n,outdir:b,seed:42}),i=await T(),a=await Promise.all((r.plots??[]).map(async e=>k(await i.FS.readFile(e))));return await i.evalRVoid(`unlink(list.files("${b}", full.names = TRUE))`),{ok:!1,output:``,notes:[],error:null,...r,plots:a}}var j=new Map(l(o).map(e=>[e.id,e.code])),M=new Map,N=null,P=()=>N??=i(`session`).then(e=>e??{branches:{main:l(`# Single-cell RNA-seq with Seurat, on the public PBMC3k dataset (10x Genomics).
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
#' mitochondrial genes (\`percent.mt\`, genes whose names start with \`MT-\`).
#' Each violin shows the spread of one number over all cells. A broken or dying cell
#' loses cytoplasmic RNA, so it shows few genes and a high mitochondrial percentage.
pbmc[["percent.mt"]] <- PercentageFeatureSet(pbmc, pattern = "^MT-")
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
`)},runs:{},changes:{}}),F=async()=>a(`session`,await P());function I(e,t){if(!e.branches[t])throw Error(`no branch named '${t}'`);return e.branches[t]}async function L(e){let t=[],n=null,r=await f(e);for(let[i,a]of e.entries()){let e=r[i],o=M.has(e)&&await D(e);o||(S(`Running: ${a.title}…`),M.set(e,await A(e,n,a.code)));let s=M.get(e);if(t.push({cell_id:a.id,key:e,result:s,reused:o}),!s.ok){M.delete(e);break}n=e}return t}async function R(e,t){let n=C(e.runs[t]).at(-1);e.runs[t]=await L(I(e,t));let r=C(e.runs[t]).at(-1);n&&r&&n!==r&&await D(n)&&(e.changes[t]=h(await E({op:`compare`,before:n,after:r})));let i=new Set(Object.values(e.runs).flatMap(e=>C(e)));await E({op:`keep`,keys:[...i]});for(let e of M.keys())i.has(e)||M.delete(e);await F()}async function z(e,t){let n=C(e.runs[t]).at(-1);n&&!await D(n)&&await L(I(e,t))}async function B(e,t){let n=I(e,t),r=await f(n),i=new Map((e.runs[t]??[]).map(e=>[e.cell_id,e]));return{branch:t,branches:Object.keys(e.branches),cells:n.map((e,t)=>{let n=i.get(e.id),a=n?.key===r[t]?n.result:null;return{...e,params:u(e.code),verified:j.get(e.id)===e.code,result:a,reused:!!a&&n.reused}}),change:e.changes[t]??[],chat:[],tutor_ready:!1}}var V=Promise.resolve();async function H(e,t){let n=new URL(e,location.href),r=await P(),i=t?.branch??n.searchParams.get(`branch`)??`main`,a=async(e=i)=>new Response(JSON.stringify(await B(r,e)));switch(n.pathname.slice(n.pathname.lastIndexOf(`/api/`))){case`/api/state`:return a();case`/api/run`:return await R(r,i),a();case`/api/edit`:{let e=I(r,i).find(e=>e.id===t.cell);if(!e)throw Error(`no cell named '${t.cell}'`);let n=t.code??d(e.code,t.param,t.value);return u(n),await z(r,i),e.code=n,await R(r,i),a()}case`/api/fork`:{let e=t.name;if(r.branches[e])throw Error(`a branch named '${e}' already exists`);return r.branches[e]=structuredClone(I(r,i)),r.runs[e]=[...r.runs[i]??[]],await F(),a(e)}case`/api/export`:return new Response(g(I(r,i),await E({op:`versions`})));case`/api/egress`:return new Response(`[]`);default:throw Error(`The tutor is not in the browser version yet. It is available in the installed app.`)}}function U(e,t){let n=V.then(()=>H(e,t));return V=n.catch(()=>void 0),n}export{U as call};